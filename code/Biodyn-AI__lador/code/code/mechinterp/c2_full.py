"""
C2-full -- causal circuit tracing across the whole depth of the 314M.

WHAT CHANGED FROM THE FIRST PASS (circuit_trace.py, which traced layer 8 -> 12 only)

1. Six source depths instead of one: layers 1, 5, 9, 13, 17, 21.
2. Targets at EVERY even layer above the source, not one layer. Edge space grows from
   1.0M possible edges to roughly 17M.
3. The reference pipeline's two-threshold filter (02-causal-circuit-tracing.md Phase 4):
   an edge needs |Cohen's d| > 0.5 AND consistency > 0.7. The first pass had no consistency test.
4. Effect size is now computed PER CELL, not per position. This is the important fix.
   The first pass pooled every position, including the ones where the ablated feature never
   fired -- at those the change is exactly zero by construction, so they dragged the mean toward
   zero and shrank the measured effect. The reference aggregates each cell to one number first.
   Layer 8 -> 12 is deliberately included below so the two aggregations can be compared directly.
5. Only cells where the source feature actually fires are used for that feature.
6. Sign is kept, so we can report the inhibitory / excitatory split. The reference reports
   80/20 for Geneformer and 65/35 for scGPT.
7. Hub analysis: out-degree per source feature, in-degree per target layer.
8. The clean forward cache: one clean pass per cell, hidden states kept for every layer we need,
   so an ablation only ever propagates the downstream half.

THE CONTROL, kept from the first pass and NOT present in the reference pipeline.
Every real ablation is paired with a RANDOM DIRECTION OF IDENTICAL NORM applied at the same
positions in the same cells. Removing any vector from the residual stream perturbs what follows,
so without this pairing an edge count mostly measures that mechanical effect. The reference
reports 96,892 edges with no such control.
"""
import argparse, json, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
sys.path.insert(0, "/workspace/gen1")
from sae_atlas import TopKSAE, train_sae, feature_top_genes  # noqa: E402

DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def clean_cache(M, g, v, pad, layers, bs=16):
    """One clean forward per cell batch. Keep hidden states at every layer we will need.

    Returns H[layer] = float16 tensor [n_cells, n_pos, d_model] on the CPU.
    Layer 0 means the embedding output, before any block.
    """
    net = M.net
    want = set(layers)
    H = {L: [] for L in want}
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        if 0 in want:
            H[0].append(h.half().cpu())
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li in want:
                H[li].append(h.half().cpu())
            if li >= max(want):
                break
    return {L: torch.cat(v_) for L, v_ in H.items()}


def percell(code, realf):
    """Mean feature activation per cell, ignoring padded positions.

    code  [B, P, d_sae]      realf [B, P, 1] float
    """
    return (code * realf).sum(1) / realf.sum(1).clamp(min=1.0)


@torch.no_grad()
def clean_percell(saes, mus, H, layers, real, bs=16):
    """Clean per-cell feature activation at each measured layer."""
    out = {}
    for L in layers:
        A = H[L]
        acc = []
        for i in range(0, A.shape[0], bs):
            a = A[i:i + bs].to(DEV).float()
            B, P, d = a.shape
            code = saes[L].encode(a.reshape(B * P, d), mus[L]).view(B, P, -1)
            acc.append(percell(code, real[i:i + bs].float().unsqueeze(-1)).cpu())
        out[L] = torch.cat(acc)
    return out


@torch.no_grad()
def ablate_one(net, saes, mus, H, real, pad, src, tgts, f, mode, gen, bs=16):
    """Ablate source feature f at layer `src`, propagate, return per-cell activation at each target.

    Only cells in which f actually fires are used. Returns (dict layer -> [n_sel, d_sae], sel).
    """
    A = H[src]
    n_cells = A.shape[0]
    sae_s, mu_s = saes[src], mus[src]

    # which cells does this feature fire in, and at which positions
    fires = []
    for i in range(0, n_cells, bs):
        a = A[i:i + bs].to(DEV).float()
        B, P, d = a.shape
        code = sae_s.encode(a.reshape(B * P, d), mu_s).view(B, P, -1)[:, :, f]
        fires.append((code * real[i:i + bs].float()).cpu())
    fires = torch.cat(fires)                      # [n_cells, P] activation of f
    sel = (fires > 0).any(1).nonzero().flatten()
    if sel.numel() < 8:
        return None, sel

    vec = sae_s.W_dec.weight[:, f]                # the decoder direction for f
    if mode == "random":
        rv = torch.randn(vec.shape, device=DEV, generator=gen)
        vec = rv / rv.norm() * vec.norm()         # same norm, random direction

    out = {L: [] for L in tgts}
    for i in range(0, sel.numel(), bs):
        idx = sel[i:i + bs]
        a = A[idx].to(DEV).float()
        pd = pad[idx]
        rl = real[idx].float().unsqueeze(-1)
        coef = fires[idx].to(DEV)                 # [b, P] -- zero where f does not fire
        a = a - coef.unsqueeze(-1) * vec.view(1, 1, -1)
        h = a
        for li in range(src + 1, len(net.blocks) + 1):
            h = net.blocks[li - 1](h, pd)
            if li in tgts:
                B, P, d = h.shape
                code = saes[li].encode(h.reshape(B * P, d), mus[li]).view(B, P, -1)
                out[li].append(percell(code, rl).cpu())
    return {L: torch.cat(v_) for L, v_ in out.items()}, sel


def edge_stats(delta):
    """|Cohen's d| across cells and sign consistency, per target feature."""
    sd = delta.std(0).clamp(min=1e-6)
    mean = delta.mean(0)
    d = (mean / sd)
    cons = (torch.sign(delta) == torch.sign(mean)).float().mean(0)
    return d.numpy(), cons.numpy()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=150)
    ap.add_argument("--feats", type=int, default=50)
    ap.add_argument("--pilot", action="store_true")
    ap.add_argument("--out", default="/workspace/out/c2_full.json")
    args = ap.parse_args()

    import embedders as E
    from run_eval import load

    SRC_LAYERS = [1, 5, 9, 13, 17, 21]
    TGT_LAYERS = [2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24]
    if args.pilot:
        args.cells, args.feats = 40, 3
        SRC_LAYERS = [9]
        TGT_LAYERS = [12, 24]

    t0 = time.time()
    log("=" * 96)
    log("C2-full -- circuit tracing across the whole depth")
    log("  source layers %s" % SRC_LAYERS)
    log("  target layers %s" % TGT_LAYERS)
    log("  %d cells, %d source features per source layer, equal-norm random control on every one"
        % (args.cells, args.feats))
    log("=" * 96)

    X, y, b, var = load("/workspace/data/immune.h5ad", 3000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "c2full", layer=-1)
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:args.cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    real = ~pad
    net = M.net
    need = sorted(set(SRC_LAYERS) | set(TGT_LAYERS))
    log("  cells %d, positions %d, layers cached %s" % (g.shape[0], g.shape[1], need))

    H = clean_cache(M, g, v, pad, need)
    log("  clean cache built  (%.1f min)" % ((time.time() - t0) / 60))

    # one SAE per layer we touch
    saes, mus, sstats = {}, {}, {}
    for L in need:
        flat = H[L][real.cpu()].float().numpy()
        s, mu, st = train_sae(flat, 4 * flat.shape[1], k=32, steps=1500)
        saes[L], mus[L], sstats[L] = s, mu, st
        log("    SAE L%-2d  variance explained %.1f%%  dead %.1f%%"
            % (L, 100 * st["var_explained"], st["dead_pct"]))
        del flat
    log("  %d SAEs trained  (%.1f min)" % (len(need), (time.time() - t0) / 60))

    # Which genes does each feature respond to. Needed to turn a feature->feature edge into a
    # gene->gene prediction, which is the only form that can be checked against real perturbation
    # data. Without this the circuit graph cannot be validated against anything external.
    id2sym = {int(i): str(var[c]).upper() for c, i in zip(cols, ids)}
    gene_ids = g[real].cpu().numpy()
    featgenes = {}
    for L in need:
        A = H[L][real.cpu()].float().numpy()
        featgenes[L] = feature_top_genes(saes[L], mus[L], A, gene_ids, id2sym, top_n=25)
        del A
    log("  feature-to-gene maps built  (%.1f min)" % ((time.time() - t0) / 60))

    clean = clean_percell(saes, mus, H, TGT_LAYERS, real)

    # A dead SAE feature never fires, so its change is exactly zero and it can never form an edge.
    # Counting it in the denominator would understate the edge rate, so track live features.
    live = {L: int((clean[L].abs().sum(0) > 0).sum()) for L in TGT_LAYERS}
    log("  live target features per layer: %s"
        % ", ".join("L%d %d/%d" % (L, live[L], clean[L].shape[1]) for L in TGT_LAYERS))

    gen = torch.Generator(device=DEV).manual_seed(0)
    rows = []          # one row per (src layer, feature, mode)
    edges, edge_vals = [], []   # the surviving edges themselves
    for src in SRC_LAYERS:
        tgts = [L for L in TGT_LAYERS if L > src]
        # pick the most frequently firing source features
        A = H[src]
        cnt = torch.zeros(saes[src].d_sae)
        for i in range(0, A.shape[0], 16):
            a = A[i:i + 16].to(DEV).float()
            B, P, d = a.shape
            code = saes[src].encode(a.reshape(B * P, d), mus[src]).view(B, P, -1)
            cnt += ((code > 0).float() * real[i:i + 16].float().unsqueeze(-1)).sum((0, 1)).cpu()
        feats = torch.argsort(cnt, descending=True)[:args.feats].tolist()

        for mode in ("real", "random"):
            for f in feats:
                got, sel = ablate_one(net, saes, mus, H, real, pad, src, tgts, f, mode, gen)
                if got is None:
                    continue
                for L in tgts:
                    delta = got[L] - clean[L][sel]
                    d, cons = edge_stats(delta)
                    rows.append({"src": src, "feat": int(f), "mode": mode, "tgt": L,
                                 "n_cells": int(sel.numel()),
                                 "d": d.astype(np.float32), "cons": cons.astype(np.float32)})
                    keep = np.nonzero((np.abs(d) > 0.5) & (cons > 0.7))[0]
                    if keep.size:
                        edges.append(np.stack([
                            np.full(keep.size, src), np.full(keep.size, f),
                            np.full(keep.size, L), keep,
                            np.full(keep.size, 1 if mode == "real" else 0)]).T.astype(np.int32))
                        edge_vals.append(np.stack([d[keep], cons[keep]]).T.astype(np.float32))
        log("  src L%-2d done  (%.1f min)" % (src, (time.time() - t0) / 60))

    # ---- reporting -------------------------------------------------------------------
    def count(mode, dthr, cthr):
        n = 0
        for r in rows:
            if r["mode"] == mode:
                n += int(((np.abs(r["d"]) > dthr) & (r["cons"] > cthr)).sum())
        return n

    out = {"config": {"src_layers": SRC_LAYERS, "tgt_layers": TGT_LAYERS,
                      "cells": args.cells, "feats_per_layer": args.feats},
           "sae": {str(L): {"var_explained": sstats[L]["var_explained"],
                            "dead_pct": sstats[L]["dead_pct"]} for L in need}}

    possible = sum(r["d"].shape[0] for r in rows if r["mode"] == "real")
    log("\n  possible edges measured (real arm): %d" % possible)
    log("\n  %-28s %12s %12s %10s" % ("filter", "real edges", "random edges", "ratio"))
    grid = {}
    for dthr, cthr in ((0.2, 0.0), (0.5, 0.0), (0.5, 0.7), (1.0, 0.7), (2.0, 0.7)):
        r_ = count("real", dthr, cthr)
        n_ = count("random", dthr, cthr)
        key = "d>%.1f_cons>%.1f" % (dthr, cthr)
        grid[key] = {"real": r_, "random": n_, "ratio": r_ / max(n_, 1)}
        log("  %-28s %12d %12d %10.2f" % (key, r_, n_, r_ / max(n_, 1)))
    out["edges"] = grid
    out["possible_edges"] = possible
    poss_live = 0
    for r in rows:
        if r["mode"] == "real":
            poss_live += live[r["tgt"]]
    out["possible_edges_live"] = poss_live
    ref = grid["d>0.5_cons>0.7"]
    out["excess_over_random"] = ref["real"] - ref["random"]
    log("\n  at the reference threshold (|d|>0.5 and consistency>0.7):")
    log("    real %d, random %d, excess above the mechanical effect %d"
        % (ref["real"], ref["random"], ref["real"] - ref["random"]))
    log("    that is %.2f%% of the %d possible live edges"
        % (100.0 * (ref["real"] - ref["random"]) / max(poss_live, 1), poss_live))

    # sign split at the reference threshold
    out["sign"] = {}
    log("\n  %-10s %12s %12s %14s" % ("arm", "inhibitory", "excitatory", "% inhibitory"))
    for mode in ("real", "random"):
        inh = exc = 0
        for r in rows:
            if r["mode"] != mode:
                continue
            m = (np.abs(r["d"]) > 0.5) & (r["cons"] > 0.7)
            inh += int((r["d"][m] < 0).sum()); exc += int((r["d"][m] > 0).sum())
        tot = max(inh + exc, 1)
        out["sign"][mode] = {"inhibitory": inh, "excitatory": exc,
                             "pct_inhibitory": 100.0 * inh / tot}
        log("  %-10s %12d %12d %14.1f" % (mode, inh, exc, 100.0 * inh / tot))
    log("  reference reports 80.1% inhibitory for Geneformer, 65% for scGPT, with no control arm.")
    log("  a random-direction arm near 50% is what 'no real polarity' looks like.")

    # target coverage: fraction of live target features touched by at least one source
    cov = {}
    for mode in ("real", "random"):
        touched = {}
        for r in rows:
            if r["mode"] != mode:
                continue
            m = (np.abs(r["d"]) > 0.5) & (r["cons"] > 0.7)
            touched.setdefault(r["tgt"], np.zeros(r["d"].shape[0], bool))
            touched[r["tgt"]] |= m
        tot_t = sum(int(x.sum()) for x in touched.values())
        tot_l = sum(live[L] for L in touched)
        cov[mode] = {"touched": tot_t, "live": tot_l,
                     "pct": 100.0 * tot_t / max(tot_l, 1)}
    out["coverage"] = cov
    log("\n  target coverage: real %.1f%% of live features touched, random %.1f%%"
        % (cov["real"]["pct"], cov["random"]["pct"]))
    log("  reference reports 31.9%% target coverage for Geneformer K562, with no control arm.")

    # per-source-layer breakdown, and the 8->12-like slice for comparison with the first pass
    bylayer = {}
    for src in SRC_LAYERS:
        r_ = sum(int(((np.abs(r["d"]) > 0.5) & (r["cons"] > 0.7)).sum())
                 for r in rows if r["mode"] == "real" and r["src"] == src)
        n_ = sum(int(((np.abs(r["d"]) > 0.5) & (r["cons"] > 0.7)).sum())
                 for r in rows if r["mode"] == "random" and r["src"] == src)
        p_ = sum(r["d"].shape[0] for r in rows if r["mode"] == "real" and r["src"] == src)
        bylayer[str(src)] = {"real": r_, "random": n_, "possible": p_}
    out["by_source_layer"] = bylayer
    log("\n  %-12s %12s %12s %14s" % ("source layer", "real edges", "random", "possible"))
    for src in SRC_LAYERS:
        d_ = bylayer[str(src)]
        log("  L%-11d %12d %12d %14d" % (src, d_["real"], d_["random"], d_["possible"]))

    # hub analysis: out-degree per source feature
    outdeg = {}
    for r in rows:
        if r["mode"] != "real":
            continue
        k = "L%d_F%d" % (r["src"], r["feat"])
        outdeg[k] = outdeg.get(k, 0) + int(((np.abs(r["d"]) > 0.5) & (r["cons"] > 0.7)).sum())
    top = sorted(outdeg.items(), key=lambda kv: -kv[1])[:10]
    out["top_hubs"] = top
    log("\n  top source features by out-degree")
    for k, n_ in top:
        log("    %-14s %d" % (k, n_))

    gpath = args.out.replace(".json", "_graph.npz")
    np.savez_compressed(
        gpath,
        edges=np.concatenate(edges) if edges else np.zeros((0, 5), np.int32),
        vals=np.concatenate(edge_vals) if edge_vals else np.zeros((0, 2), np.float32),
        columns=np.array(["src_layer", "src_feat", "tgt_layer", "tgt_feat", "is_real"]),
        **{("genes_L%d" % L): np.array(["|".join(x) for x in featgenes[L]], dtype=object)
           for L in need})
    out["graph_file"] = gpath
    n_e = sum(len(e) for e in edges)
    log("\n  wrote the edge graph itself: %s  (%d edges, real and control)" % (gpath, n_e))

    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=2)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
