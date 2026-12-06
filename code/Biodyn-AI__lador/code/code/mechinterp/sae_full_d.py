"""
SAE paper replication -- STAGE D: the causal half.

  #8/#9 causal feature patching -- specificity ratio.
        paper: Geneformer L11 median 2.36x, 60% of features above 2x, top feature 114.5x;
               scGPT L7 median 0.98x, 0/50 above 2x (attributed to proxy expression values).
  #11   perturbation response mapping on CRISPRi.
        paper: 92% of knockdowns move at least one feature; mean 2.54 responding features per
               target; only 3/48 TFs (6.2%) produce a TARGET-SPECIFIC response against a >=30%
               success target; mean specific features per target 0.03.

TWO THINGS THIS DOES THAT THE PAPER DOES NOT.

1. EVERY ablation is paired with a RANDOM DIRECTION OF IDENTICAL NORM. Removing any vector from the
   residual stream perturbs what follows. On this same model, circuit tracing showed that mechanical
   effect reproduces 77% of what looked like causal edges. A specificity ratio without this control
   cannot separate "this feature carries that gene" from "something was removed".
2. The specificity ratio is reported against its own random-direction ratio, not against 1.0.

ADAPTATION, forced and worth stating: the paper's metric divides logit changes over a gene
vocabulary. Our model has no logit vector -- one scalar expression bin per position. So disruption
is the change in predicted bin, split into positions whose gene IS in the feature's own top-gene
list versus positions whose gene is not. Same idea, different units.
"""
import argparse, json, os, sys, time
import numpy as np
import torch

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
def run_with_ablation(net, sae, mu, layer, g, v, pad, kill, mode, gen, bs=16):
    preds = []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == layer and kill is not None:
                B, P, d = h.shape
                flat = h.reshape(B * P, d)
                code = sae.encode(flat, mu)[:, kill:kill + 1]
                vec = sae.W_dec.weight[:, kill]
                if mode == "random":
                    rv = torch.randn(vec.shape, device=DEV, generator=gen)
                    vec = rv / rv.norm() * vec.norm()
                h = (flat - code * vec[None, :]).view(B, P, d)
        preds.append(net.dec(h).squeeze(-1).float().cpu())
    return torch.cat(preds)


@torch.no_grad()
def causal_specificity(M, sae, mu, layer, g, v, pad, featgenes, id2sym, n_feat=50, seed=0):
    net = M.net
    gen = torch.Generator(device=DEV).manual_seed(seed)
    base = run_with_ablation(net, sae, mu, layer, g, v, pad, None, "real", gen)
    gcpu = g.cpu().numpy(); pcpu = pad.cpu().numpy()
    sym_grid = np.empty(gcpu.shape, dtype=object)
    for r in range(gcpu.shape[0]):
        for c in range(gcpu.shape[1]):
            sym_grid[r, c] = id2sym.get(int(gcpu[r, c]))

    usable = [f for f in range(sae.d_sae) if len(set(featgenes[f])) >= 3]
    usable = usable[:n_feat]
    rows = []
    for f in usable:
        own = set(x.upper() for x in featgenes[f])
        inown = np.array([[(s in own) for s in row] for row in sym_grid]) & (~pcpu)
        offm = (~inown) & (~pcpu)
        if inown.sum() < 5 or offm.sum() < 50:
            continue
        r_ = {}
        for mode in ("real", "random"):
            d = (run_with_ablation(net, sae, mu, layer, g, v, pad, f, mode, gen) - base).abs().numpy()
            t = float(d[inown].mean()); o = float(d[offm].mean())
            r_[mode] = {"target": t, "offtarget": o, "ratio": t / max(o, 1e-12)}
        rows.append({"feature": int(f), "n_own_positions": int(inown.sum()), **r_})
    return rows


@torch.no_grad()
def percell_features(M, sae, mu, layer, X, cols, ids, n_cells, bs=16):
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    out = []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == layer:
                break
        B, P, d = h.shape
        code = sae.encode(h.reshape(B * P, d), mu).view(B, P, -1)
        m = (~pd).float().unsqueeze(-1)
        out.append(((code * m).sum(1) / m.sum(1).clamp(min=1)).float().cpu())
    return torch.cat(out).numpy()


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="/workspace/sae_atlas_full")
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layer", type=int, default=10)
    ap.add_argument("--cells", type=int, default=120)
    ap.add_argument("--n-feat", type=int, default=50)
    ap.add_argument("--out", default="/workspace/out/sae_stageD.json")
    args = ap.parse_args()
    import anndata as ad
    import embedders as E
    from run_eval import load
    from scipy.stats import mannwhitneyu
    t0 = time.time()
    log("=" * 100)
    log("SAE paper replication -- STAGE D: causal patching and perturbation response")
    log("=" * 100)

    X, y, b, var = load("/workspace/data/immune.h5ad", 2500)
    M = E.Scratch(args.ckpt, "saeD", layer=-1)
    cols, ids = M.map_genes(var)
    id2sym = {int(i): str(var[c]).upper() for c, i in zip(cols, ids)}
    fg = json.load(open(os.path.join(args.dir, "featgenes_L%d.json" % args.layer)))
    d_model = M.net.gene_emb.weight.shape[1]
    sae, mu = load_sae(os.path.join(args.dir, "sae_L%d.pt" % args.layer), d_model)

    G, V, NN = M.tokenize(X[:args.cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)

    log("\n  #8/#9 CAUSAL FEATURE PATCHING at layer %d" % args.layer)
    rows = causal_specificity(M, sae, mu, args.layer, g, v, pad, fg, id2sym, args.n_feat)
    if rows:
        rr = np.array([x["real"]["ratio"] for x in rows])
        nr = np.array([x["random"]["ratio"] for x in rows])
        log("    features tested                    %d" % len(rows))
        log("    median specificity, REAL ablation  %.2fx" % np.median(rr))
        log("    median specificity, RANDOM control %.2fx   <-- the paper has no such control"
            % np.median(nr))
        log("    features above 2x (real)           %.0f%%" % (100 * (rr > 2).mean()))
        log("    features above 2x (random)         %.0f%%" % (100 * (nr > 2).mean()))
        log("    top feature (real)                 %.1fx" % rr.max())
        log("    paper: Geneformer L11 median 2.36x, 60%% above 2x; scGPT L7 median 0.98x, 0%%")
        rep_c = {"n": len(rows), "median_real": float(np.median(rr)),
                 "median_random": float(np.median(nr)),
                 "pct_above_2x_real": float(100 * (rr > 2).mean()),
                 "pct_above_2x_random": float(100 * (nr > 2).mean()),
                 "max_real": float(rr.max()), "rows": rows}
    else:
        rep_c = {"error": "no feature had enough own-gene positions"}
        log("    no feature had enough of its own genes present to score")

    log("\n  #11 PERTURBATION RESPONSE MAPPING (Adamson CRISPRi)")
    A = ad.read_h5ad("/workspace/data/adamson.h5ad")
    lab = A.obs["perturbation"].astype(str).values
    low = np.char.lower(lab.astype(str))
    ctrl = (np.char.find(low, "(mod)") >= 0) | (np.char.find(low, "gal4") >= 0)
    sym_a = np.array([str(s).upper() for s in A.var.index])
    cols_a, ids_a = M.map_genes(sym_a)
    Xc = A.X
    ctrl_idx = np.where(ctrl)[0][:300]
    act_ctrl = percell_features(M, sae, mu, args.layer, Xc[ctrl_idx], cols_a, ids_a, len(ctrl_idx))
    targets = [p for p in sorted(set(lab[~ctrl])) if (lab == p).sum() >= 30]
    n_any, n_spec, resp_counts, spec_counts = 0, 0, [], []
    spec_null, n_spec_null = [], 0
    rng_ctrl = np.random.default_rng(0)
    all_syms = sorted({s_ for fo in [set(x.upper() for x in fg[f]) for f in range(len(fg))]
                       for s_ in fo})
    feat_own = [set(x.upper() for x in fg[f]) for f in range(len(fg))]
    for p in targets[:60]:
        gname = p.split("_")[0].upper()
        rows_p = np.where(lab == p)[0][:150]
        act_p = percell_features(M, sae, mu, args.layer, Xc[rows_p], cols_a, ids_a, len(rows_p))
        pv = []
        for f in range(act_p.shape[1]):
            a, c_ = act_p[:, f], act_ctrl[:, f]
            if a.std() < 1e-9 and c_.std() < 1e-9:
                pv.append(1.0); continue
            try:
                pv.append(mannwhitneyu(a, c_).pvalue)
            except Exception:
                pv.append(1.0)
        pv = np.array(pv)
        order = np.argsort(pv)
        q = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
        sig_fdr = set(order[q < 0.05].tolist())
        # An FDR gate alone flags almost every feature at these sample sizes -- the first run
        # reported 818 of 4096 responders against the paper's 2.54. Significance is not the same
        # as a response worth calling one, so require a real effect size as well.
        pooled = np.sqrt((act_p.var(0) + act_ctrl.var(0)) / 2.0) + 1e-12
        coh = np.abs(act_p.mean(0) - act_ctrl.mean(0)) / pooled
        sig = np.array([f for f in range(len(pv)) if f in sig_fdr and coh[f] > 0.8], dtype=int)
        resp_counts.append(len(sig))
        spec = [f for f in sig if gname in feat_own[f]]
        spec_counts.append(len(spec))
        # CONTROL the paper does not run: score the same responders against a RANDOM gene.
        # With hundreds of responders a "specific" hit can arrive by chance alone.
        rgene = rng_ctrl.choice(all_syms)
        spec_null.append(len([f for f in sig if rgene in feat_own[f]]))
        n_any += int(len(sig) > 0); n_spec += int(len(spec) > 0)
        n_spec_null += int(spec_null[-1] > 0)
    n_t = len(targets[:60])
    log("    targets tested                         %d" % n_t)
    log("    knockdowns moving >=1 feature          %.0f%%   (paper 92%%)" % (100 * n_any / max(n_t, 1)))
    log("    mean responding features per target    %.2f   (paper 2.54)" % np.mean(resp_counts))
    log("    TARGET-SPECIFIC responses              %.1f%%  (paper 6.2%%, target >=30%%)"
        % (100 * n_spec / max(n_t, 1)))
    log("    mean specific features per target      %.2f   (paper 0.03)" % np.mean(spec_counts))
    log("    -- the control the paper does not run --")
    log("    SPECIFIC responses for a RANDOM gene    %.1f%%" % (100 * n_spec_null / max(n_t, 1)))
    log("    mean specific features, random gene     %.2f" % np.mean(spec_null))
    log("    excess of real over random gene         %+.1f points"
        % (100 * (n_spec - n_spec_null) / max(n_t, 1)))
    rep_p = {"n_targets": n_t, "pct_any": 100.0 * n_any / max(n_t, 1),
             "mean_responding": float(np.mean(resp_counts)),
             "pct_specific": 100.0 * n_spec / max(n_t, 1),
             "mean_specific": float(np.mean(spec_counts)),
             "pct_specific_random_gene": 100.0 * n_spec_null / max(n_t, 1),
             "mean_specific_random_gene": float(np.mean(spec_null)),
             "effect_size_gate": "FDR<0.05 and Cohen d>0.8"}

    with open(args.out, "w") as fh:
        json.dump({"causal_patching": rep_c, "perturbation": rep_p, "layer": args.layer},
                  fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
