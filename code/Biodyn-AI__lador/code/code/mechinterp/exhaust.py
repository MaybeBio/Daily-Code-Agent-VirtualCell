"""
arXiv 2603.11940 EXPERIMENT 1 -- exhaustive circuit tracing.

Stage 2 traced 30 well-annotated source features per layer, chosen BY annotation quality. That
sampling systematically excludes unannotated but computationally central features. This traces
EVERY active feature at one layer.

  paper (Geneformer L5): 4,065 features with activation frequency >= 0.001, traced to L6/L11/L17,
    1,393,850 significant edges, a 27x expansion over Stage 2's 52,116 on 30 features.
    Heavy-tailed hubs: 1.8% of features carry disproportionate connectivity.
    40% of the top-20 hubs are COMPLETELY UNANNOTATED.
    Top-20 hub annotation rate 60% vs 53.8% overall -- not significantly enriched.
    Conclusion: computational importance and biological annotation are not correlated, so the map
    drawn by annotation-biased sampling misrepresents the territory.

OURS: source layer 10 (this model's best readout layer), targets L12, L17, L24. Every SAE feature
above the same 0.001 activation-frequency floor.

THE CONTROL THE PAPER DOES NOT HAVE. Every real feature ablation is paired with an EQUAL-NORM RANDOM
DIRECTION at the same positions. On this model that control has already erased the edge counts, the
coverage, the polarity split and the CRISPRi validation. A hub distribution that looks the same in
both arms is a property of removing a vector, not of the circuit.
"""
import argparse, json, os, sys, time, warnings
import numpy as np
import torch
from scipy.stats import mannwhitneyu, fisher_exact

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
def cache_layers(M, g, v, pad, layers, bs=12):
    net = M.net
    want = set(layers); H = {L: [] for L in want}
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li in want:
                H[li].append(h.half().cpu())
            if li >= max(want):
                break
    return {L: torch.cat(x) for L, x in H.items()}


@torch.no_grad()
def percell(sae, mu, A, real, bs=12):
    out = []
    for i in range(0, A.shape[0], bs):
        a = A[i:i + bs].to(DEV).float()
        B, P, d = a.shape
        code = sae.encode(a.reshape(B * P, d), mu).view(B, P, -1)
        m = real[i:i + bs].float().unsqueeze(-1).to(DEV)
        out.append(((code * m).sum(1) / m.sum(1).clamp(min=1)).cpu())
    return torch.cat(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--dir", default="/workspace/sae_atlas_full")
    ap.add_argument("--src", type=int, default=10)
    ap.add_argument("--tgts", default="12,17,24")
    ap.add_argument("--cells", type=int, default=60)
    ap.add_argument("--min-freq", type=float, default=0.001)
    ap.add_argument("--out", default="/workspace/out/exhaust.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time()
    tg = [int(x) for x in args.tgts.split(",")]
    log("=" * 100)
    log("EXHAUSTIVE CIRCUIT TRACING -- every active feature at layer %d -> %s" % (args.src, tg))
    log("=" * 100)
    X, y, b_, var = load("/workspace/data/immune.h5ad", 1500)
    M = E.Scratch(args.ckpt, "ex", layer=-1)
    net = M.net
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:args.cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    real_m = ~pad
    d_model = net.gene_emb.weight.shape[1]
    H = cache_layers(M, g, v, pad, [args.src] + tg)
    sae_s, mu_s = load_sae(os.path.join(args.dir, "sae_L%d.pt" % args.src), d_model)
    saes = {L: load_sae(os.path.join(args.dir, "sae_L%d.pt" % L), d_model) for L in tg}
    clean = {L: percell(saes[L][0], saes[L][1], H[L], real_m) for L in tg}

    # activation frequency of every source feature
    A = H[args.src]
    cnt = torch.zeros(sae_s.d_sae)
    npos = 0
    for i in range(0, A.shape[0], 12):
        a = A[i:i + 12].to(DEV).float()
        B, P, dd = a.shape
        code = sae_s.encode(a.reshape(B * P, dd), mu_s).view(B, P, -1)
        rm = real_m[i:i + 12].float().unsqueeze(-1).to(DEV)
        cnt += ((code > 0).float() * rm).sum((0, 1)).cpu()
        npos += int(rm.sum())
    freq = (cnt / max(npos, 1)).numpy()
    feats = [int(f) for f in np.where(freq >= args.min_freq)[0]]
    log("  %d of %d features above the %.3f activation-frequency floor  (paper: 4,065)"
        % (len(feats), sae_s.d_sae, args.min_freq))
    log("  %d cells, %d real positions, targets %s" % (args.cells, int(real_m.sum()), tg))

    gen = torch.Generator(device=DEV).manual_seed(0)
    outdeg = {"real": np.zeros(sae_s.d_sae), "random": np.zeros(sae_s.d_sae)}
    n_edges = {"real": 0, "random": 0}
    mid = list(range(args.src + 1, max(tg) + 1))
    for n_, f in enumerate(feats):
        fires = []
        for i in range(0, A.shape[0], 12):
            a = A[i:i + 12].to(DEV).float()
            B, P, dd = a.shape
            code = sae_s.encode(a.reshape(B * P, dd), mu_s).view(B, P, -1)[:, :, f]
            fires.append((code * real_m[i:i + 12].float().to(DEV)).cpu())
        fires = torch.cat(fires)
        sel = (fires > 0).any(1).nonzero().flatten()
        if sel.numel() < 8:
            continue
        vec0 = sae_s.W_dec.weight[:, f]
        for mode in ("real", "random"):
            vec = vec0
            if mode == "random":
                rv = torch.randn(vec0.shape, device=DEV, generator=gen)
                vec = rv / rv.norm() * vec0.norm()
            got = {L: [] for L in tg}
            for i in range(0, sel.numel(), 12):
                idx = sel[i:i + 12]
                h = A[idx].to(DEV).float()
                pd = pad[idx]
                rl = real_m[idx].float().unsqueeze(-1).to(DEV)
                coef = fires[idx].to(DEV)
                h = h - coef.unsqueeze(-1) * vec.view(1, 1, -1)
                for li in mid:
                    h = net.blocks[li - 1](h, pd)
                    if li in tg:
                        B, P, dd = h.shape
                        code = saes[li][0].encode(h.reshape(B * P, dd), saes[li][1]).view(B, P, -1)
                        got[li].append(((code * rl).sum(1) / rl.sum(1).clamp(min=1)).cpu())
            for L in tg:
                delta = torch.cat(got[L]) - clean[L][sel]
                sd = delta.std(0).clamp(min=1e-6)
                dd_ = (delta.mean(0) / sd)
                cs = (torch.sign(delta) == torch.sign(delta.mean(0))).float().mean(0)
                keep = int((((dd_.abs() > 0.5) & (cs > 0.7)).sum()))
                outdeg[mode][f] += keep
                n_edges[mode] += keep
        if (n_ + 1) % 250 == 0:
            log("    %d/%d features  (%.1f min)  real edges so far %s"
                % (n_ + 1, len(feats), (time.time() - t0) / 60, format(n_edges["real"], ",")))

    log("\n  TOTAL EDGES: real %s, random-direction control %s  (paper: 1,393,850)"
        % (format(n_edges["real"], ","), format(n_edges["random"], ",")))
    rep = {"n_features": len(feats), "n_edges": n_edges, "src": args.src, "tgts": tg}

    # heavy-tailed hub analysis
    log("\n  HUB DISTRIBUTION  (paper: 1.8%% of features carry disproportionate connectivity)")
    log("  %-9s %12s %12s %14s %16s" % ("arm", "mean deg", "max deg", "top 1.8% share", "gini"))
    for mode in ("real", "random"):
        dg = outdeg[mode][outdeg[mode] > 0]
        if not len(dg):
            continue
        srt = np.sort(dg)[::-1]
        k = max(int(0.018 * len(srt)), 1)
        share = srt[:k].sum() / max(srt.sum(), 1e-9)
        x = np.sort(dg); n = len(x)
        gini = float((2 * np.arange(1, n + 1) - n - 1).dot(x) / (n * x.sum() + 1e-9))
        rep.setdefault("hubs", {})[mode] = {"mean": float(dg.mean()), "max": float(dg.max()),
                                            "top1p8_share": float(share), "gini": gini,
                                            "n_nonzero": int(len(dg))}
        log("  %-9s %12.1f %12.0f %13.3f %16.3f" % (mode, dg.mean(), dg.max(), share, gini))

    # annotation of the top hubs vs everything else
    fg = json.load(open(os.path.join(args.dir, "featgenes_L%d.json" % args.src)))
    libs = {}
    for fn in ("go_bp.gmt", "kegg.gmt", "reactome.gmt"):
        p = "/workspace/%s" % fn
        if os.path.exists(p):
            for line in open(p):
                q = line.rstrip("\n").split("\t")
                if len(q) > 2:
                    libs[q[0]] = set(x.split(",")[0].strip().upper() for x in q[2:] if x.strip())

    def annotated(f):
        gs = set(fg[f]) if f < len(fg) else set()
        if len(gs) < 3:
            return False
        return any(len(gs & m) >= 3 for m in libs.values())

    log("\n  ANNOTATION OF HUBS  (paper: 40%% of the top-20 hubs are completely unannotated;")
    log("                       top-20 rate 60%% vs 53.8%% overall, not significantly enriched)")
    for mode in ("real", "random"):
        dg = outdeg[mode]
        top = list(np.argsort(-dg)[:20])
        top_ann = sum(annotated(int(f)) for f in top)
        allf = [f for f in feats if dg[f] > 0]
        overall = sum(annotated(int(f)) for f in allf) / max(len(allf), 1)
        a_, b_ = top_ann, 20 - top_ann
        c_ = int(overall * len(allf)); d_ = len(allf) - c_
        orr, pv = fisher_exact([[a_, b_], [c_, d_]])
        rep.setdefault("hub_annotation", {})[mode] = {
            "top20_annotated": top_ann, "top20_unannotated_pct": 100.0 * (20 - top_ann) / 20,
            "overall_pct": 100.0 * overall, "odds_ratio": float(orr), "p": float(pv)}
        log("  %-9s top-20 annotated %d/20 (%.0f%% UNannotated)   overall %.1f%%   OR %.2f (p %.3f)"
            % (mode, top_ann, 100.0 * (20 - top_ann) / 20, 100.0 * overall, orr, pv))

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
