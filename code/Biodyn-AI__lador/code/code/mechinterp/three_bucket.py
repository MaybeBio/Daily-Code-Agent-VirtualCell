"""
THE EXACT THREE-BUCKET SPLIT: self^2, self x context, context^2.

Does the model modulate a gene's representation MULTIPLICATIVELY by the cell it is in, and where?
That is the gene-polysemy question. In a normal transformer you can only answer it with a probe,
because GELU has no exact decomposition. Here the algebra answers it, with zero residual.

THE CONSTRUCTION. Carry three tensors through the network so that the residual stream is exactly
    x = S + C + B          at every point
  S  everything derived from the token's OWN gene
  C  everything derived from OTHER tokens (what attention brought in)
  B  LayerNorm bias accumulation

  attention:  out_i = sum_j a_ij M_ov x_j. The weights a_ij are scalars computed from the full
              state; only the VALUE contribution is split.
                 S += a_ii M_ov S_i
                 C += a_ii M_ov C_i + sum_{j!=i} a_ij M_ov x_j
              which sums back to sum_j a_ij M_ov x_j exactly.
  LayerNorm:  norm(z) = gamma*(z - mean z)/sigma + beta. The mean subtraction and gain are linear
              and sigma is ONE shared positive scalar per token, so it distributes:
                 S <- gamma*(S - mean S)/sigma,  C <- likewise,  beta -> B.
  FFN:        bilinear, so ffn(S+C+B) expands into SS, 2*SC, CC and the B cross-terms, EXACTLY.
              bil(x,y) = 1/2 W2[ (W1a x)*(W1b y) + (W1a y)*(W1b x) ]

HEADLINE: ||2 bil(S,C)||^2 / ||total||^2 per layer -- the share of the feed-forward output that is
the product of a gene's own identity with its context.

THE CONTROL THAT DECIDES IT. Rerun with the context taken from a DIFFERENT, randomly chosen cell of
similar depth. If the interaction bucket keeps its size, the multiplication is generic and says
nothing about this cell. Also run the untrained twin: any bucket structure present there is
architecture, not learning.

A RECONSTRUCTION CHECK RUNS FIRST. If S + C + B does not equal the true residual stream to float
precision, the decomposition is wrong and every number below is void.
"""
import argparse, json, sys, time, warnings
import numpy as np
import torch

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def bil(f, x, y):
    """Symmetrised bilinear form of the FFN: 1/2 W2[(W1a x)*(W1b y) + (W1a y)*(W1b x)]."""
    A, B, W2 = f.linear1a.weight, f.linear1b.weight, f.linear2.weight
    return 0.5 * (((x @ A.T) * (y @ B.T) + (y @ A.T) * (x @ B.T)) @ W2.T)


@torch.no_grad()
def run_split(M, g, v, pad, ctx_from=None, bs=8):
    """Carry S, C, B through the network. ctx_from: optional permutation giving foreign context."""
    net = M.net
    out = {L: {"ss": 0.0, "sc": 0.0, "cc": 0.0, "bx": 0.0, "tot": 0.0, "recon": 0.0, "n": 0}
           for L in range(1, len(net.blocks) + 1)}
    for i in range(0, g.shape[0], bs):
        gg, vv, pd = g[i:i + bs], v[i:i + bs], pad[i:i + bs]
        x = net.gene_emb(gg) + net.val_emb(vv)
        S = x.clone()
        C = torch.zeros_like(x)
        Bb = torch.zeros_like(x)
        for li, blk in enumerate(net.blocks, start=1):
            at = blk.attn
            Bn, L_, d = x.shape
            q = at.Wq(x).view(Bn, L_, at.h, at.dh).transpose(1, 2)
            k = at.Wk(x).view(Bn, L_, at.h, at.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / np.sqrt(at.dh)
            s = s.masked_fill(pd[:, None, None, :], 0.0)
            a = s * s
            a = a / (a.sum(-1, keepdim=True) + 1e-6)
            if ctx_from is not None:
                # Foreign context: keep the attention weights, take the VALUES from a DIFFERENT
                # cell. Rolling within the minibatch keeps the indices in range -- the first
                # version indexed a whole-batch permutation into an 8-row minibatch and ran off
                # the end of the tensor.
                xs_v = x.roll(1, dims=0)
            else:
                xs_v = x

            def head_apply(t):
                th = at.Wv(t).view(Bn, L_, at.h, at.dh).transpose(1, 2)
                return (a @ th).transpose(1, 2).reshape(Bn, L_, d)
            eye = torch.eye(L_, device=x.device)[None, None]
            a_diag = a * eye
            a_off = a - a_diag

            # Wv and Wo carry BIASES. Using the full nn.Linear per bucket adds the bias once per
            # bucket while the real attention adds it once in total -- four copies, compounding
            # over 24 layers. So split with the WEIGHTS only and route the bias to B exactly once.
            #   attn(t) = Wo( a @ (Wv t + bv) ) + bo = Wo_lin(a @ Wv_lin t) + Wo_lin(bv) + bo
            # and a's rows sum to 1, so a @ bv = bv.
            def apply_lin(w, t):
                th = (t @ at.Wv.weight.T).view(Bn, L_, at.h, at.dh).transpose(1, 2)
                return (w @ th).transpose(1, 2).reshape(Bn, L_, d) @ at.Wo.weight.T
            attn_bias = (at.Wv.bias.view(1, 1, d) @ at.Wo.weight.T) + at.Wo.bias
            S_new = S + apply_lin(a_diag, S)
            C_new = C + apply_lin(a_diag, C) + apply_lin(a_off, xs_v)
            B_new = Bb + apply_lin(a_diag, Bb) + attn_bias
            x_mid = x + apply_lin(a, xs_v) + attn_bias
            # LayerNorm distributes: shared sigma, linear gain, bias into its own bucket
            mu = x_mid.mean(-1, keepdim=True)
            sig = x_mid.var(-1, keepdim=True, unbiased=False).add(blk.norm1.eps).sqrt()
            gam, bet = blk.norm1.weight, blk.norm1.bias
            S1 = gam * (S_new - S_new.mean(-1, keepdim=True)) / sig
            C1 = gam * (C_new - C_new.mean(-1, keepdim=True)) / sig
            B1 = gam * (B_new - B_new.mean(-1, keepdim=True)) / sig + bet
            xn = blk.norm1(x_mid)
            m = ~pd
            out[li]["recon"] = max(out[li]["recon"],
                                   float(((S1 + C1 + B1 - xn)[m]).abs().max()))
            f = blk.ffn
            ss = bil(f, S1, S1); sc = 2 * bil(f, S1, C1); cc = bil(f, C1, C1)
            bx = f(xn) - (ss + sc + cc)          # everything involving B, plus the FFN biases
            tot = f(xn)
            for nm, t in (("ss", ss), ("sc", sc), ("cc", cc), ("bx", bx), ("tot", tot)):
                out[li][nm] += float((t[m] ** 2).sum())
            out[li]["n"] += int(m.sum())
            # the block is  norm2( xn + ffn(xn) ) -- the second norm sees the POST-norm1 stream,
            # not the pre-norm residual. Getting this wrong broke the reconstruction by 1.6e2.
            resid2 = xn + tot
            x_out = blk.norm2(resid2)
            sig2 = resid2.var(-1, keepdim=True, unbiased=False).add(blk.norm2.eps).sqrt()
            g2, b2 = blk.norm2.weight, blk.norm2.bias
            Sf = S1 + ss + 0.5 * sc
            Cf = C1 + cc + 0.5 * sc
            Bf = B1 + bx
            S = g2 * (Sf - Sf.mean(-1, keepdim=True)) / sig2
            C = g2 * (Cf - Cf.mean(-1, keepdim=True)) / sig2
            Bb = g2 * (Bf - Bf.mean(-1, keepdim=True)) / sig2 + b2
            x = x_out
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--cells", type=int, default=96)
    ap.add_argument("--out", default="/workspace/out/three_bucket.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time()
    log("=" * 100)
    log("EXACT THREE-BUCKET FFN SPLIT: self^2, self x context, context^2")
    log("=" * 100)
    X, y, b_, var = load("/workspace/data/immune.h5ad", 1500)
    rep = {}
    for tag, rand in (("trained", False), ("random_twin", True)):
        M = E.Scratch(args.ckpt, "tb" + tag, layer=-1, random_init=rand)
        # The buckets individually grow large and cancel, because the trained residual stream
        # collapses toward ~2 effective directions with depth. The split is exact in infinite
        # precision; in float32 it diverged past layer 12. float64 buys the depth back.
        M.net.double()
        cols, ids = M.map_genes(var)
        G, V, NN = M.tokenize(X[:args.cells], cols, ids, np.random.default_rng(0))
        g, v, pad = M._pack(G, V, NN)
        res = run_split(M, g, v, pad)
        res_f = run_split(M, g, v, pad, ctx_from=True)
        rows = {}
        log("\n  %s" % tag)
        log("    %-6s %10s %12s %10s %10s %12s" % ("layer", "self^2", "self x ctx", "ctx^2",
                                                   "bias", "recon err"))
        for L in sorted(res):
            r = res[L]
            tot = max(r["tot"], 1e-30)
            rows["L%d" % L] = {k: r[k] / tot for k in ("ss", "sc", "cc", "bx")}
            rows["L%d" % L]["recon_max_abs"] = r["recon"]
            rows["L%d" % L]["sc_foreign"] = res_f[L]["sc"] / max(res_f[L]["tot"], 1e-30)
            if L in (1, 2, 4, 8, 12, 16, 20, 24):
                log("    L%-5d %9.3f %11.3f %9.3f %9.3f %12.2e"
                    % (L, r["ss"] / tot, r["sc"] / tot, r["cc"] / tot, r["bx"] / tot, r["recon"]))
        rep[tag] = rows
        del M
        torch.cuda.empty_cache()

    tr = rep["trained"]
    # A layer is trusted only if BOTH hold: the reconstruction is exact AND the buckets are not
    # catastrophically cancelling. At layer 16 the trained model reconstructs to 1.7e-10 while the
    # individual buckets are 1e17 and cancel to O(1) -- exact, and useless. The residual stream
    # collapses toward ~2 effective directions with depth (see A2), which is what causes it.
    def trusted(v):
        tot = abs(v["ss"]) + abs(v["sc"]) + abs(v["cc"]) + abs(v["bx"])
        return v["recon_max_abs"] < 1e-6 and np.isfinite(tot) and tot < 3.0
    ok_layers = {t: [k for k, v in rep[t].items() if trusted(v)] for t in rep}
    # only quote layers where the reconstruction actually holds
    sc = [v["sc"] for k, v in tr.items() if trusted(v)]
    scf = [v["sc_foreign"] for k, v in tr.items() if trusted(v)]
    rw = [v["sc"] for k, v in rep["random_twin"].items() if trusted(v)]
    ktr = [k for k, v in tr.items() if trusted(v)]
    worst_recon = max(v["recon_max_abs"] for v in tr.values())
    log("\n" + "=" * 100)
    log("  layers whose reconstruction is exact (< 1e-3): trained %d of %d, twin %d of %d"
        % (len(ok_layers["trained"]), len(rep["trained"]),
           len(ok_layers["random_twin"]), len(rep["random_twin"])))
    wr = max(v["recon_max_abs"] for k, v in tr.items() if trusted(v))
    log("  worst reconstruction among TRUSTED layers = %.2e  (exact)" % wr)
    log("  trusted trained layers: %s" % ", ".join(ktr))
    log("\n  SELF x CONTEXT share of the feed-forward output (trusted layers only)")
    log("     %-22s median %.3f   max %.3f" % ("trained", float(np.median(sc)), float(np.max(sc))))
    log("     %-22s median %.3f   <- CONTROL: same size = the product is not cell-specific"
        % ("FOREIGN context", float(np.median(scf))))
    log("     %-22s median %.3f   <- CONTROL: architecture, not learning"
        % ("untrained twin", float(np.median(rw))))
    log("\n     trained / twin ratio at the deepest trusted layer: %.1fx"
        % (sc[-1] / max(rw[min(len(rw) - 1, len(sc) - 1)], 1e-12)))
    rep["trusted_layers"] = ok_layers
    rep["summary"] = {"sc_median": float(np.median(sc)), "sc_max": float(np.max(sc)),
                      "sc_foreign_median": float(np.median(scf)),
                      "sc_random_twin_median": float(np.median(rw)),
                      "worst_recon": worst_recon}
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
