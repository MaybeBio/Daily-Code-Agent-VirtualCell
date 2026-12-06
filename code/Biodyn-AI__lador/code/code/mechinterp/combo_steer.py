"""
arXiv 2603.11940 EXPERIMENTS 2 and 3.

EXPERIMENT 2 -- higher-order combinatorial ablation.
  Stage 2 tested only single features. This ablates all 7 non-empty subsets of a triplet and asks
  whether the combined effect is the SUM of the parts (additive), LESS than the sum (redundant), or
  MORE (synergy -- a higher-order logical gate).
  paper: redundancy ratio deepens monotonically, single 1.00 -> pairwise 0.74 -> three-way 0.59,
  and ZERO synergy at third order (0.14% of triplet-target pairs superadditive over 5,000 targets).
  Conclusion drawn there: the architecture is fundamentally subadditive, no higher-order gates.

EXPERIMENT 3 -- trajectory-guided feature steering.
  Stage 1 found "switch features" whose activation tracks differentiation pseudotime, but only
  observationally. This amplifies a switch feature by alpha in {2,5} in EARLY-pseudotime cells,
  propagates, and asks whether the cell moves toward maturity.
  paper: layer position almost perfectly predicts direction. L17 features (3/3) push toward maturity
  in 100% of cells; L0 features (5/5) mostly push away (0.08-0.58, mean 0.34).

CONTROLS THROUGHOUT, none of which the paper runs:
  * every ablation and every steer is paired with an EQUAL-NORM RANDOM DIRECTION;
  * for steering, the untrained twin, so a direction effect that is architecture rather than
    learning is visible;
  * the maturity axis is built from the data's own pseudotime, never from the model.
"""
import argparse, itertools, json, os, sys, time, warnings
import numpy as np
import torch
from scipy.stats import spearmanr

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
from sae_atlas import TopKSAE  # noqa: E402
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def load_sae(path, d_model):
    d = torch.load(path, map_location="cpu", weights_only=False)
    s = TopKSAE(d_model, d["d_sae"], d["k"]).to(DEV)
    s.W_enc.load_state_dict(d["W_enc"]); s.W_dec.load_state_dict(d["W_dec"])
    return s.eval(), d["mu"].to(DEV)


@torch.no_grad()
def hidden_at(M, g, v, pad, layer, bs=12):
    net = M.net
    out = []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == layer:
                break
        out.append(h.half().cpu())
    return torch.cat(out)


@torch.no_grad()
def propagate(net, h0, pad, src, tgt, sae_t, mu_t, real, bs=12):
    out = []
    for i in range(0, h0.shape[0], bs):
        h = h0[i:i + bs].to(DEV).float()
        pd = pad[i:i + bs]
        rl = real[i:i + bs].float().unsqueeze(-1).to(DEV)
        for li in range(src + 1, tgt + 1):
            h = net.blocks[li - 1](h, pd)
        B, P, d = h.shape
        code = sae_t.encode(h.reshape(B * P, d), mu_t).view(B, P, -1)
        out.append(((code * rl).sum(1) / rl.sum(1).clamp(min=1)).cpu())
    return torch.cat(out)


@torch.no_grad()
def final_state(net, h0, pad, src, bs=12):
    """Mean-pooled last-layer representation, the thing we ask to move toward maturity."""
    out = []
    for i in range(0, h0.shape[0], bs):
        h = h0[i:i + bs].to(DEV).float()
        pd = pad[i:i + bs]
        rl = (~pd).float().unsqueeze(-1).to(DEV)
        for li in range(src + 1, len(net.blocks) + 1):
            h = net.blocks[li - 1](h, pd)
        out.append(((h * rl).sum(1) / rl.sum(1).clamp(min=1)).cpu())
    return torch.cat(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--dir", default="/workspace/sae_atlas_full")
    ap.add_argument("--cells", type=int, default=120)
    ap.add_argument("--out", default="/workspace/out/combo_steer.json")
    args = ap.parse_args()
    import anndata as ad
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time(); rng = np.random.default_rng(0)
    log("=" * 100)
    log("EXPERIMENTS 2 (three-way ablation) and 3 (trajectory steering)")
    log("=" * 100)
    X, y, b_, var = load("/workspace/data/immune.h5ad", 6000)
    import anndata as _ad
    _A = _ad.read_h5ad("/workspace/data/immune.h5ad", backed="r")
    _pt_full = np.asarray(_A.obs["dpt_pseudotime"].values, float)[:X.shape[0]]
    # Taking the first N cells left only 21 of 120 with a pseudotime value, so the steering test
    # ran on 7 early and 7 late cells. Select cells that HAVE pseudotime instead.
    _have = np.where(np.isfinite(_pt_full))[0]
    _sel = _have[:args.cells] if len(_have) >= args.cells else _have
    X = X[_sel]; y = np.asarray(y)[_sel]
    PT = _pt_full[_sel]
    log("  %d cells selected, all with pseudotime (of %d available)" % (len(_sel), len(_have)))
    M = E.Scratch(args.ckpt, "cs", layer=-1)
    net = M.net
    d_model = net.gene_emb.weight.shape[1]
    cols, ids = M.map_genes(var)
    rep = {}

    # ================= EXPERIMENT 2 =================
    SRC, TGT = 10, 17
    G, V, NN = M.tokenize(X[:args.cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    real = ~pad
    realc = real.cpu()          # the SAE codes live on the CPU; keep a matching mask
    A = hidden_at(M, g, v, pad, SRC)
    sae_s, mu_s = load_sae(os.path.join(args.dir, "sae_L%d.pt" % SRC), d_model)
    sae_t, mu_t = load_sae(os.path.join(args.dir, "sae_L%d.pt" % TGT), d_model)
    base = propagate(net, A, pad, SRC, TGT, sae_t, mu_t, real)

    codes = []
    for i in range(0, A.shape[0], 12):
        a = A[i:i + 12].to(DEV).float()
        B, P, d = a.shape
        codes.append(sae_s.encode(a.reshape(B * P, d), mu_s).view(B, P, -1).cpu())
    codes = torch.cat(codes)
    freq = ((codes > 0).float() * realc.float().unsqueeze(-1)).sum((0, 1)) / max(int(realc.sum()), 1)
    top = torch.argsort(freq, descending=True)[:24].tolist()
    triplets = [tuple(top[i:i + 3]) for i in range(0, 24, 3)]
    log("\n  EXPERIMENT 2 -- three-way ablation, %d triplets of the most active features at L%d"
        % (len(triplets), SRC))

    gen = torch.Generator(device=DEV).manual_seed(0)

    def ablate(fs, mode):
        h = A.clone()
        for f in fs:
            coef = codes[:, :, f] * realc.float()
            vec = sae_s.W_dec.weight[:, f]
            if mode == "random":
                rv = torch.randn(vec.shape, device=DEV, generator=gen)
                vec = rv / rv.norm() * vec.norm()
            h = h - (coef.unsqueeze(-1) * vec.view(1, 1, -1).cpu().float()).half()
        return propagate(net, h, pad, SRC, TGT, sae_t, mu_t, real)

    res = {}
    for mode in ("real", "random"):
        singles, pairs, triples, syn_n, syn_d = [], [], [], 0, 0
        for tri in triplets:
            eff = {}
            for r_ in (1, 2, 3):
                for sub in itertools.combinations(tri, r_):
                    eff[sub] = (ablate(sub, mode) - base).abs().mean(0).numpy()
            for f in tri:
                singles.append(eff[(f,)].sum())
            # The redundancy ratio is an AGGREGATE: how much of the additive prediction the
            # combined ablation actually realises. The first version divided elementwise per
            # target, and targets whose individual effect is ~0 sent the ratio to 9e4.
            for sub in itertools.combinations(tri, 2):
                s_ = sum(eff[(f,)] for f in sub)
                pairs.append(float(eff[sub].sum() / max(s_.sum(), 1e-12)))
            s3 = sum(eff[(f,)] for f in tri)
            triples.append(float(eff[tri].sum() / max(s3.sum(), 1e-12)))
            # Synergy is counted only on targets the singles actually move, so noise near zero
            # cannot be called superadditive.
            live = s3 > np.percentile(s3, 50)
            syn_n += int((eff[tri][live] > s3[live] * 1.05).sum()); syn_d += int(live.sum())
        res[mode] = {"pairwise_redundancy": float(np.mean(pairs)),
                     "threeway_redundancy": float(np.mean(triples)),
                     "synergy_pct": 100.0 * syn_n / max(syn_d, 1)}
        log("     %-8s single 1.000   pairwise %.3f   three-way %.3f   superadditive %.2f%%"
            % (mode, np.mean(pairs), np.mean(triples), 100.0 * syn_n / max(syn_d, 1)))
    log("     paper: 1.00 -> 0.74 -> 0.59, superadditive 0.14%")
    rep["exp2"] = res

    # ================= EXPERIMENT 3 =================
    log("\n  EXPERIMENT 3 -- trajectory-guided steering")
    pt = PT[:args.cells]
    ok = np.isfinite(pt)
    log("     pseudotime present for %d of %d cells, range %.3f-%.3f"
        % (int(ok.sum()), len(pt), np.nanmin(pt), np.nanmax(pt)))
    early = np.where(ok & (pt <= np.nanpercentile(pt[ok], 30)))[0]
    late = np.where(ok & (pt >= np.nanpercentile(pt[ok], 70)))[0]
    log("     %d early cells, %d late cells" % (len(early), len(late)))

    steer = {}
    for tag, rand in (("trained", False), ("random_twin", True)):
        Mx = E.Scratch(args.ckpt, "cs" + tag, layer=-1, random_init=rand)
        netx = Mx.net
        for L in (0, 10, 17, 24):
            Ls = max(L, 1)
            Ax = hidden_at(Mx, g, v, pad, Ls)
            sx, mx = load_sae(os.path.join(args.dir, "sae_L%d.pt" % Ls), d_model)
            cx = []
            for i in range(0, Ax.shape[0], 12):
                a = Ax[i:i + 12].to(DEV).float()
                B, P, d = a.shape
                cx.append(sx.encode(a.reshape(B * P, d), mx).view(B, P, -1).cpu())
            cx = torch.cat(cx)
            pc = ((cx * realc.float().unsqueeze(-1)).sum(1)
                  / realc.float().sum(1, keepdim=True).clamp(min=1))
            # switch features: activation tracks pseudotime
            rho = np.array([spearmanr(pc[ok, f].numpy(), pt[ok]).statistic
                            for f in range(0, pc.shape[1], 8)])
            cand = np.arange(0, pc.shape[1], 8)[np.argsort(-np.abs(np.nan_to_num(rho)))[:3]]
            st0 = final_state(netx, Ax, pad, Ls)
            axis = (st0[late].mean(0) - st0[early].mean(0))
            axis = axis / (axis.norm() + 1e-12)
            for f in cand:
                for alpha in (2.0, 5.0):
                    for mode in ("real", "random"):
                        vec = sx.W_dec.weight[:, int(f)]
                        if mode == "random":
                            rv = torch.randn(vec.shape, device=DEV, generator=gen)
                            vec = rv / rv.norm() * vec.norm()
                        h = Ax.clone()
                        coef = cx[:, :, int(f)] * realc.float()
                        h = h + ((alpha - 1) * coef.unsqueeze(-1)
                                 * vec.view(1, 1, -1).cpu().float()).half()
                        st1 = final_state(netx, h, pad, Ls)
                        mov = ((st1 - st0)[early] @ axis).numpy()
                        steer.setdefault("%s_L%d_a%g_%s" % (tag, L, alpha, mode), []).append(
                            float((mov > 0).mean()))
        del Mx
        torch.cuda.empty_cache()
    log("     fraction of early cells pushed TOWARD maturity  (paper: L17 1.00, L0 mean 0.34)")
    log("     %-14s %8s %10s %10s" % ("arm", "layer", "alpha=2", "alpha=5"))
    ex3 = {}
    for tag in ("trained", "random_twin"):
        for L in (0, 10, 17, 24):
            row = []
            for alpha in (2.0, 5.0):
                k = "%s_L%d_a%g_real" % (tag, L, alpha)
                row.append(float(np.mean(steer.get(k, [np.nan]))))
            kr = "%s_L%d_a5_random" % (tag, L)
            ex3["%s_L%d" % (tag, L)] = {"a2": row[0], "a5": row[1],
                                        "random_dir_a5": float(np.mean(steer.get(kr, [np.nan])))}
            log("     %-14s L%-7d %10.3f %10.3f   (random direction a=5: %.3f)"
                % (tag, L, row[0], row[1], ex3["%s_L%d" % (tag, L)]["random_dir_a5"]))
    rep["exp3"] = ex3
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
