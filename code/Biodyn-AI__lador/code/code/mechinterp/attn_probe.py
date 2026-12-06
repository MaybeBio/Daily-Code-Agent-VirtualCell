"""Premise check: is sqnorm attention actually sparser than softmax, and does it give exact zeros?

The interpretability case for this architecture partly rests on a = s^2 / sum s^2 behaving
differently from softmax. Two claims are worth separating, because one of them may simply be false:

  CLAIM A "exact zeros". a_ij = 0 exactly when s_ij = 0 exactly. But s_ij is a float dot product,
          so exact zeros have measure zero -- I expect this to hold only at padding positions.
          If so the claim should be dropped from the paper before anyone builds on it.
  CLAIM B "different tail". softmax decays as exp(s); sqnorm decays as s^2. Polynomial decay is
          MUCH slower than exponential, so sqnorm attention may be more DIFFUSE, not sparser.
          That would invert the usual intuition and is worth knowing early.

Measured on the same cells for our model and scGPT:
  exact-zero fraction        over real (non-pad) positions only
  participation ratio        1 / sum_j a_ij^2 -- the effective number of genes attended to
  top-1 and top-10 mass      how concentrated the row is
"""
import sys, json
import numpy as np
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
import embedders as E
from run_eval import load


def row_stats(a, valid):
    """a: (B,H,L,L) attention rows. valid: (B,L) bool for real tokens."""
    out = {}
    B, H, L, _ = a.shape
    m = valid[:, None, :, None] & valid[:, None, None, :]
    sel = a[m.expand_as(a)].reshape(-1)
    out["exact_zero_frac"] = float((sel == 0).float().mean())
    out["below_1e-8"] = float((sel.abs() < 1e-8).float().mean())
    rows = a * m.expand_as(a).float()
    s = rows.sum(-1, keepdim=True).clamp(min=1e-12)
    p = rows / s
    keep = valid[:, None, :].expand(B, H, L)
    pr = 1.0 / (p ** 2).sum(-1).clamp(min=1e-12)
    out["participation_ratio"] = float(pr[keep].mean())
    top = p.topk(min(10, L), dim=-1).values
    out["top1_mass"] = float(top[..., 0][keep].mean())
    out["top10_mass"] = float(top.sum(-1)[keep].mean())
    out["n_valid_per_row"] = float(valid.sum(1).float().mean())
    return out


if __name__ == "__main__":
    X, y, b, var = load("/workspace/data/immune.h5ad", 64)
    rep = {}

    # ---- ours: sqnorm quadratic attention
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "ours_314M", layer=10)
    cols, ids = M.map_genes(var)
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:32], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    valid = ~pad
    caught = {}
    def mk_hook(i):
        def hook(mod, inp, out):
            x, p = inp[0], inp[1]
            B, L, _ = x.shape
            q = mod.Wq(x).view(B, L, mod.h, mod.dh).transpose(1, 2)
            k = mod.Wk(x).view(B, L, mod.h, mod.dh).transpose(1, 2)
            import math
            s = (q @ k.transpose(-2, -1)) / math.sqrt(mod.dh)
            s = s.masked_fill(p[:, None, None, :], 0.0)
            a = s * s
            a = a / (a.sum(-1, keepdim=True) + 1e-6)
            caught[i] = a.detach().float()
        return hook
    hs = [blk.attn.register_forward_hook(mk_hook(i)) for i, blk in enumerate(M.net.blocks)]
    with torch.no_grad():
        M._run(g, v, pad)
    for h in hs: h.remove()
    for li in (0, len(M.net.blocks) // 2, len(M.net.blocks) - 1):
        if li in caught:
            rep["ours_314M_layer%d" % li] = row_stats(caught[li], valid)
    del M, caught
    torch.cuda.empty_cache()

    # ---- scGPT: softmax attention, same cells
    S = E.ScGPT(layer=6)
    cols2, ids2 = S.map_genes(var)
    Gs, Vs, Ms = S.tokenize(X[:32], cols2, ids2, np.random.default_rng(0))
    Gs = torch.from_numpy(Gs).cuda(); Vs = torch.from_numpy(Vs).cuda(); Ms = torch.from_numpy(Ms).cuda()
    caught2 = {}
    def mk_hook2(i):
        def hook(mod, inp, out):
            import torch.nn.functional as F
            x = inp[0]
            B, L, Dm = x.shape
            qkv = mod.Wqkv(x).view(B, L, 3, mod.h, mod.dh).permute(2, 0, 3, 1, 4)
            q, k, _ = qkv
            import math
            s = (q @ k.transpose(-2, -1)) / math.sqrt(mod.dh)
            s = s.masked_fill(~Ms[:, None, None, :], float("-inf"))
            caught2[i] = F.softmax(s, dim=-1).detach().float()
        return hook
    hs2 = [blk.register_forward_hook(mk_hook2(i)) for i, blk in enumerate(S.blocks)]
    with torch.no_grad():
        S._fwd(Gs, Vs, Ms, upto=S.layer)
    for h in hs2: h.remove()
    for li in (0, len(S.blocks) // 2, len(S.blocks) - 1):
        if li in caught2:
            rep["scgpt_layer%d" % li] = row_stats(caught2[li], Ms)

    print("=" * 104)
    print("ATTENTION SPARSITY -- sqnorm (ours) vs softmax (scGPT), same 32 cells")
    print("=" * 104)
    print("%-22s %12s %11s %14s %10s %10s %9s"
          % ("model / layer", "exact zeros", "<1e-8", "particip.ratio", "top1 mass", "top10", "row len"))
    for k, v in rep.items():
        print("%-22s %11.4f%% %10.4f%% %14.1f %10.4f %10.4f %9.0f"
              % (k, 100 * v["exact_zero_frac"], 100 * v["below_1e-8"], v["participation_ratio"],
                 v["top1_mass"], v["top10_mass"], v["n_valid_per_row"]))
    json.dump(rep, open("/workspace/out/attn_sparsity.json", "w"), indent=1)
    print("\nparticipation ratio = effective number of genes a row attends to.")
    print("Lower = sparser. Compare each model against its own row length.")
