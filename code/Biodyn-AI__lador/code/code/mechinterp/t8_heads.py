"""
T8 -- attention head taxonomy from the weights alone, and whether it predicts behaviour.

Per head, from weights only:
  M_qk = Wq_h^T Wk_h / sqrt(d_head)      M_ov = Wo_h Wv_h
  - effective rank of each (exp of the entropy of the normalised singular values)
  - top-2 singular mass
  - symmetric fraction  ||sym(M_qk)||_F^2 / ||M_qk||_F^2

WHY SYMMETRY IS THE INTERESTING NUMBER HERE. This model has no positional embedding, so it is
order-invariant over genes: sorting by expression is a truncation rule, not a position code. In an
order-invariant model a symmetric QK means a genuinely mutual interaction between two genes, and an
asymmetric one means a directed interaction. The floor for a random matrix is 0.50, NOT zero, so
0.73 must be reported against 0.50.

THE CONTROL, which is the whole point. A weights-only taxonomy is worth nothing unless it predicts
what the head does in a real cell. Two tests:
  1. Does weight symmetry predict the symmetry of the head's ACTUAL attention matrix in cells?
  2. Does ablating a head change the model's masked-value prediction, and does the taxonomy say
     which heads matter?
Both are run against a random-weights twin, so anything the architecture produces on its own is
visible.
"""
import json, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def eff_rank(M):
    """exp(entropy of the normalised squared singular values). Reported out of d_head."""
    s = torch.linalg.svdvals(M.float())
    p = (s ** 2) / (s ** 2).sum().clamp(min=1e-12)
    p = p[p > 0]
    return float(torch.exp(-(p * p.log()).sum()))


def top2_mass(M):
    s = torch.linalg.svdvals(M.float()) ** 2
    return float(s[:2].sum() / s.sum().clamp(min=1e-12))


def sym_frac(M):
    """||sym(M)||_F^2 / ||M||_F^2. A random matrix gives 0.5, which is the floor to quote."""
    S = 0.5 * (M + M.T)
    return float((S ** 2).sum() / (M ** 2).sum().clamp(min=1e-12))


@torch.no_grad()
def weight_taxonomy(net):
    rows = []
    for li, blk in enumerate(net.blocks):
        at = blk.attn
        d = at.d; h = at.h; dh = at.dh
        Wq, Wk = at.Wq.weight, at.Wk.weight          # (d, d)
        Wv, Wo = at.Wv.weight, at.Wo.weight
        for hh in range(h):
            sl = slice(hh * dh, (hh + 1) * dh)
            Mqk = (Wq[sl, :].T @ Wk[sl, :]) / np.sqrt(dh)
            Mov = Wo[:, sl] @ Wv[sl, :]
            rows.append({"layer": li, "head": hh, "d_head": dh,
                         "qk_eff_rank": eff_rank(Mqk), "ov_eff_rank": eff_rank(Mov),
                         "qk_top2_mass": top2_mass(Mqk), "ov_top2_mass": top2_mass(Mov),
                         "qk_sym_frac": sym_frac(Mqk)})
    return rows


@torch.no_grad()
def context_symmetry(M, X, var, n_cells=64, bs=8):
    """Symmetry of each head's ACTUAL attention matrix, measured in real cells.

    For each head: mean over cells of  ||sym(A)||_F^2 / ||A||_F^2  on the real (non-padded) block.
    This is the behavioural quantity the weights-only symmetry is supposed to predict.
    """
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    acc = {}
    for i in range(0, g.shape[0], bs):
        x = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        keep = ~pd
        for li, blk in enumerate(net.blocks):
            at = blk.attn
            B, L, _ = x.shape
            q = at.Wq(x).view(B, L, at.h, at.dh).transpose(1, 2)
            k = at.Wk(x).view(B, L, at.h, at.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / np.sqrt(at.dh)
            if at.__class__.__name__ == "QuadAttn":
                s = s.masked_fill(pd[:, None, None, :], 0.0)
                A = s * s
                A = A / (A.sum(-1, keepdim=True) + 1e-6)
            else:
                s = s.masked_fill(pd[:, None, None, :], float("-inf"))
                A = torch.nan_to_num(torch.softmax(s, -1), nan=0.0)
            for b in range(B):
                m = keep[b]
                sub = A[b][:, m][:, :, m].float()                 # (h, n, n)
                sy = 0.5 * (sub + sub.transpose(-1, -2))
                num = (sy ** 2).sum((-1, -2)); den = (sub ** 2).sum((-1, -2)).clamp(min=1e-12)
                for hh in range(at.h):
                    acc.setdefault((li, hh), []).append(float(num[hh] / den[hh]))
            x = blk.norm1(x + at(x, pd))
            x = blk.norm2(x + blk.ffn(x))
    return {k: float(np.mean(v_)) for k, v_ in acc.items()}


@torch.no_grad()
def head_ablation(M, X, var, n_cells=120, bs=24, mask_frac=0.4, seed=0):
    """Zero each head's output in turn; measure the drop in masked-value correlation.

    Returns the baseline correlation and a per-head drop. A taxonomy that is worth anything should
    say something about which heads matter.
    """
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(seed))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    rng = torch.Generator(device=DEV).manual_seed(seed)
    real = ~pad
    mask = (torch.rand(v.shape, device=v.device, generator=rng) < mask_frac) & real
    MASK_BIN = net.val_emb.num_embeddings - 2

    def run(kill=None):
        preds, tgts = [], []
        for i in range(0, g.shape[0], bs):
            vv = v[i:i + bs].clone()
            mm = mask[i:i + bs]
            tgt = v[i:i + bs][mm].float()
            vv[mm] = MASK_BIN
            x = net.gene_emb(g[i:i + bs]) + net.val_emb(vv)
            pd = pad[i:i + bs]
            for li, blk in enumerate(net.blocks):
                at = blk.attn
                B, L, _ = x.shape
                q = at.Wq(x).view(B, L, at.h, at.dh).transpose(1, 2)
                k = at.Wk(x).view(B, L, at.h, at.dh).transpose(1, 2)
                vh = at.Wv(x).view(B, L, at.h, at.dh).transpose(1, 2)
                s = (q @ k.transpose(-2, -1)) / np.sqrt(at.dh)
                if at.__class__.__name__ == "QuadAttn":
                    s = s.masked_fill(pd[:, None, None, :], 0.0)
                    A = s * s; A = A / (A.sum(-1, keepdim=True) + 1e-6)
                else:
                    s = s.masked_fill(pd[:, None, None, :], float("-inf"))
                    A = torch.nan_to_num(torch.softmax(s, -1), nan=0.0)
                o = A @ vh                                       # (B, h, L, dh)
                if kill is not None and kill[0] == li:
                    o[:, kill[1]] = 0.0
                x = blk.norm1(x + at.Wo(o.transpose(1, 2).reshape(B, L, at.d)))
                x = blk.norm2(x + blk.ffn(x))
            preds.append(net.dec(x)[mm].squeeze(-1).float().cpu()); tgts.append(tgt.cpu())
        p = torch.cat(preds).numpy(); t = torch.cat(tgts).numpy()
        return float(np.corrcoef(p, t)[0, 1])

    base = run(None)
    drops = {}
    for li, blk in enumerate(net.blocks):
        for hh in range(blk.attn.h):
            drops[(li, hh)] = base - run((li, hh))
    return base, drops


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    from scipy.stats import spearmanr
    t0 = time.time()
    CK = "/workspace/gen1/scratch_bilinear_314M.pt"
    log("=" * 96)
    log("T8 -- attention head taxonomy from weights alone, and whether it predicts behaviour")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 2000)

    out = {}
    for tag, rand in (("trained", False), ("random_twin", True)):
        M = E.Scratch(CK, "t8" + tag, layer=-1, random_init=rand)
        net = M.net
        tax = weight_taxonomy(net)
        ctx = context_symmetry(M, X, var)
        base, drops = head_ablation(M, X, var)
        for r in tax:
            r["ctx_sym"] = ctx.get((r["layer"], r["head"]))
            r["ablation_drop"] = drops.get((r["layer"], r["head"]))
        out[tag] = {"heads": tax, "baseline_corr": base}

        sym = np.array([r["qk_sym_frac"] for r in tax])
        cs = np.array([r["ctx_sym"] for r in tax])
        dr = np.array([r["ablation_drop"] for r in tax])
        er = np.array([r["qk_eff_rank"] for r in tax])
        t2 = np.array([r["qk_top2_mass"] for r in tax])
        dh = tax[0]["d_head"]
        log("  [%.1f min] arm done" % ((time.time() - t0) / 60))
        log("\n  %s  (%d heads, d_head %d, masked-value corr %.4f)" % (tag, len(tax), dh, base))
        log("    QK symmetric fraction   mean %.3f   range %.3f-%.3f   (random-matrix floor 0.50)"
            % (sym.mean(), sym.min(), sym.max()))
        log("    QK effective rank       mean %.1f of %d" % (er.mean(), dh))
        log("    OV effective rank       mean %.1f of %d"
            % (np.mean([r["ov_eff_rank"] for r in tax]), dh))
        log("    QK top-2 mass           mean %.3f   max %.3f" % (t2.mean(), t2.max()))
        log("    THE TEST -- does the weights-only read predict what the head does in a cell?")
        log("      weight symmetry vs in-context attention symmetry : rho %+.3f  (p %.2g)"
            % (spearmanr(sym, cs).statistic, spearmanr(sym, cs).pvalue))
        log("      weight symmetry vs ablation damage               : rho %+.3f"
            % spearmanr(sym, dr).statistic)
        log("      QK top-2 mass vs ablation damage                 : rho %+.3f"
            % spearmanr(t2, dr).statistic)
        log("      QK effective rank vs ablation damage             : rho %+.3f"
            % spearmanr(er, dr).statistic)
        out[tag]["corr"] = {
            "sym_vs_ctx_sym": float(spearmanr(sym, cs).statistic),
            "sym_vs_ctx_sym_p": float(spearmanr(sym, cs).pvalue),
            "sym_vs_ablation": float(spearmanr(sym, dr).statistic),
            "top2_vs_ablation": float(spearmanr(t2, dr).statistic),
            "effrank_vs_ablation": float(spearmanr(er, dr).statistic)}
        del M
        torch.cuda.empty_cache()

    with open("/workspace/out/t8_heads.json", "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    log("\nwrote /workspace/out/t8_heads.json  (%.1f min)" % ((time.time() - t0) / 60))
