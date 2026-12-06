"""D1 -- is the failure in the READ, or in doing it without context?

D0: a weights-only gene-gene read predicts the model's masking response at rho = -0.035, the same
as a wrong-gene permutation and the same as an untrained network.
D0b: the masking response itself is highly reproducible -- split-half rho = +0.769.

So the model's gene-to-gene behaviour is real and measurable, and the context-free read captures
none of it. That leaves one important question open, and it decides what the paper can say.

The weights-only read fixes the value slot at its mean and computes attention among a fixed panel,
with no cell. Real attention is computed inside an actual cell, where the value tokens carry real
expression bins and the softmax-free normaliser divides by the OTHER genes present. If the
data-informed attention DOES predict the masking effect, the failure is specifically about dropping
context, not about attention being the wrong channel -- and that is a precise, publishable
statement. If data-informed attention ALSO fails, then attention is simply not where the model's
gene-to-gene effect lives, which is a stronger and more surprising claim.

Three reads compared against the same measured effect, on the same cells and panel:
  weights_only       D0's read: no data at all
  attn_measured      real attention, averaged over the same cells, times the OV write norm
  attn_x_value       real attention weighted by the source gene's actual expression bin
plus the wrong-gene permutation for each, which is the only control that matters here.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from d0_faithfulness import measured_effect, weights_only_influence, score
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def measured_attention_influence(M, X, var, panel_sym, n_cells, bs=16):
    """Real attention inside real cells, accumulated per (source gene -> target gene) pair."""
    import math
    cols, ids = M.map_genes(var)
    sym_of = {int(i): str(var[c]) for c, i in zip(cols, ids)}
    want = {s: k for k, s in enumerate(panel_sym)}
    gid2panel = {}
    for i in ids:
        s = sym_of.get(int(i))
        if s in want:
            gid2panel[int(i)] = want[s]
    P = len(panel_sym)
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)

    A = np.zeros((P, P)); Aw = np.zeros((P, P)); C = np.zeros((P, P))
    caught = {}

    def hook(mod, inp, out):
        x, p = inp[0], inp[1]
        B, L, _ = x.shape
        q = mod.Wq(x).view(B, L, mod.h, mod.dh).transpose(1, 2)
        k = mod.Wk(x).view(B, L, mod.h, mod.dh).transpose(1, 2)
        vv = mod.Wv(x).view(B, L, mod.h, mod.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(mod.dh)
        s = s.masked_fill(p[:, None, None, :], 0.0)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        ov = mod.Wo.weight.view(mod.d, mod.h, mod.dh).permute(1, 2, 0)
        wn = torch.linalg.vector_norm(vv @ ov, dim=-1)               # (B,h,L)
        caught["a"] = caught.get("a", 0) + (a * wn[:, :, None, :]).sum(1).detach().float()

    hs = [blk.attn.register_forward_hook(hook) for blk in M.net.blocks]
    for i in range(0, g.shape[0], bs):
        caught.clear()
        M.net(g[i:i + bs], v[i:i + bs], pad[i:i + bs])
        a = caught["a"].cpu().numpy()                                 # (b, L, L) summed over layers
        Gb = G[i:i + bs]; Vb = V[i:i + bs]; Nb = NN[i:i + bs]
        for r in range(a.shape[0]):
            n = int(Nb[r])
            p_idx = np.array([gid2panel.get(int(Gb[r, t]), -1) for t in range(n)])
            m = p_idx >= 0
            if m.sum() < 2:
                continue
            tt = np.where(m)[0]; pp = p_idx[m]
            sub = a[r][np.ix_(tt, tt)]                                # (k,k) target x source
            A[np.ix_(pp, pp)] += sub.T                                # store as [source, target]
            Aw[np.ix_(pp, pp)] += (sub * Vb[r][tt][None, :]).T
            C[np.ix_(pp, pp)] += 1
    for h in hs:
        h.remove()
    A = np.divide(A, np.maximum(C, 1), out=np.zeros_like(A), where=C > 0)
    Aw = np.divide(Aw, np.maximum(C, 1), out=np.zeros_like(Aw), where=C > 0)
    return A, Aw


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("D1 -- weights-only vs data-informed attention, against the same measured effect")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "d1", layer=10)
    cols, ids = M.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]
    panel_ids = [int(ids[o]) for o in order]

    meas, den = measured_effect(M, X, var, panel_sym, 200)
    reads = {"weights_only": weights_only_influence(M, panel_ids, int(round(M.N_BINS / 2)))}
    A, Aw = measured_attention_influence(M, X, var, panel_sym, 200)
    reads["attn_measured"] = A
    reads["attn_x_value"] = Aw

    rng = np.random.default_rng(0)
    perm = rng.permutation(len(panel_sym))
    out = {}
    log("\n  %-18s %12s %22s %12s" % ("read", "median rho", "95% CI", "wrong-gene"))
    for nm, R in reads.items():
        s = score(R, meas, den); sp_ = score(R[perm], meas, den)
        out[nm] = {"real": s, "permuted": sp_}
        log("  %-18s %+12.4f  [%+.4f, %+.4f] %12.4f"
            % (nm, s["median_rho"], s["ci_lo"], s["ci_hi"], sp_["median_rho"]))
    log("\n  ceiling (split-half reliability of the target, from D0b): +0.7689")
    json.dump(out, open("/workspace/out/d1_context.json", "w"), indent=1)
    log("\nwrote /workspace/out/d1_context.json  (%.1f min)" % ((time.time() - t0) / 60))
