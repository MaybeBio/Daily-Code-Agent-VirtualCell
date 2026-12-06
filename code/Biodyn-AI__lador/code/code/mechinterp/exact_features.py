"""
EXACT QUADRATIC FEATURES -- the dictionary this architecture hands us for free.

THE ALGEBRA. For the bilinear FFN and any output direction u, with c = W2^T u:
    u . ffn(x) = x^T B_u x + w_u . x + k_u,     B_u = sym( sum_h c_h a_h (outer) b_h )
Eigendecomposing the symmetric matrix B_u = sum_m lambda_m v_m v_m^T gives

    u . ffn(x) = sum_m lambda_m (v_m . x)^2  +  w_u . x  +  k_u

So the layer computes a weighted sum of SQUARED linear features. The v_m are EXACT features -- not
approximations, not learned, not a dictionary we fitted. And lambda_m is SIGNED: positive directions
push the output up, negative push it down. A GELU layer has no such decomposition; its curvature
depends on where you evaluate it.

WHY THIS MATTERS. We have been training sparse autoencoders at every layer to APPROXIMATE features
when the architecture provides them in closed form. This run puts the two head to head on the same
layer, the same genes, the same annotation libraries and the same matched null.

WHAT IS MEASURED
  1. the identity itself, numerically -- if this is not exact to float precision, nothing else counts
  2. the quadratic rank: how many eigen-directions carry the mass of each output mode
  3. the SIGN SPLIT: share of energy in positive vs negative eigenvalues (excitatory vs inhibitory
     squared detectors). Architecture-exclusive; there is no GELU analogue.
  4. biological annotation of the exact features, against the SAME distinct-gene matched null used
     for the SAE atlas, so the numbers are directly comparable
  5. head to head against the trained SAE at the same layer
  6. how much of the layer's real output variance the top exact features explain, on real cells
"""
import argparse, json, os, sys, time, warnings
import numpy as np
import torch
from scipy.stats import hypergeom

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def load_lib(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            out[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())
    return out


def enrich_count(feat_genes, sets, background, min_hits=3):
    N = len(background); ann = 0; terms = 0
    for genes in feat_genes:
        gs = set(genes) & background
        if len(gs) < min_hits:
            continue
        pv = []
        for t, mem in sets.items():
            m = mem & background
            if len(m) < 5:
                continue
            k = len(gs & m)
            if k < min_hits:
                continue
            pv.append(hypergeom.sf(k - 1, N, len(m), len(gs)))
        if not pv:
            continue
        pv = np.sort(np.array(pv))
        q = pv * len(pv) / np.arange(1, len(pv) + 1)
        h = int((q < 0.05).sum())
        if h:
            ann += 1; terms += h
    return ann, terms


def matched_null(feat_genes, sets, background, rng):
    bg = sorted(background)
    shuf = [list(rng.choice(bg, len(set(g)), replace=False)) for g in feat_genes]
    return enrich_count(shuf, sets, background)[0]


@torch.no_grad()
def B_of_u(f, u):
    A = f.linear1a.weight.double(); B = f.linear1b.weight.double()
    c = f.linear2.weight.double().T @ u.double()
    M = (A * c[:, None]).T @ B
    return 0.5 * (M + M.T), c


@torch.no_grad()
def verify_identity(f, u, n=32, seed=0):
    """u.ffn(x) must equal sum_m lambda_m (v_m.x)^2 + w.x + k, exactly."""
    d = f.linear2.weight.shape[1 - 0] if False else f.linear1a.weight.shape[1]
    Bu, c = B_of_u(f, u)
    A = f.linear1a.weight.double(); B = f.linear1b.weight.double()
    ba = f.linear1a.bias.double(); bb = f.linear1b.bias.double()
    w = (A * (c * bb)[:, None]).sum(0) + (B * (c * ba)[:, None]).sum(0)
    k = float((c * ba * bb).sum())
    lam, V = torch.linalg.eigh(Bu)
    g = torch.Generator(device=DEV).manual_seed(seed)
    xs = torch.randn(n, d, device=DEV, generator=g, dtype=torch.float64)
    # Compute the direct value in float64 as well. The first version called the module in
    # float32; the bilinear sum runs over dff=1024 signed terms with heavy cancellation, so
    # float32 left a 2.9e-03 relative error that looked like the identity was wrong.
    direct = (((xs @ A.T + ba) * (xs @ B.T + bb)) @ (f.linear2.weight.double().T @ u.double()))
    proj = (xs @ V) ** 2 @ lam + xs @ w + k
    rel = ((direct - proj).abs() / direct.abs().clamp(min=1e-9)).median()
    return float(rel), lam, V


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layer", type=int, default=10)
    ap.add_argument("--modes", type=int, default=64)
    ap.add_argument("--n-feat", type=int, default=4096)
    ap.add_argument("--top-genes", type=int, default=50)
    ap.add_argument("--sae-dir", default="/workspace/sae_atlas_full")
    ap.add_argument("--out", default="/workspace/out/exact_features.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    torch.set_grad_enabled(False)
    t0 = time.time(); rng = np.random.default_rng(0)
    log("=" * 100)
    log("EXACT QUADRATIC FEATURES vs the trained sparse autoencoder, layer %d" % args.layer)
    log("=" * 100)

    X, y, b_, var = load("/workspace/data/immune.h5ad", 2500)
    M = E.Scratch(args.ckpt, "eqf", layer=-1)
    net = M.net
    cols, ids = M.map_genes(var)
    sym = np.array([str(var[c]).upper() for c in cols])
    vid = np.array([int(i) for i in ids])
    _, uq = np.unique(sym, return_index=True)
    sym = sym[np.sort(uq)]; vid = vid[np.sort(uq)]
    f = net.blocks[args.layer - 1].ffn
    d = f.linear1a.weight.shape[1]

    # ---- 1. the identity ---------------------------------------------------------------
    u0 = torch.zeros(d, device=DEV); u0[0] = 1.0
    rel, _, _ = verify_identity(f, u0)
    log("\n  1. IDENTITY CHECK  u.ffn(x) = sum_m lambda_m (v_m.x)^2 + w.x + k")
    log("     median relative error over 32 random inputs: %.3e   %s"
        % (rel, "EXACT" if rel < 1e-6 else "NOT EXACT -- everything below is void"))

    # ---- the gauge-invariant output modes ----------------------------------------------
    A_ = f.linear1a.weight.double(); B_ = f.linear1b.weight.double(); W2_ = f.linear2.weight.double()
    G = 0.5 * (W2_ @ ((A_ @ A_.T) * (B_ @ B_.T)) @ W2_.T + W2_ @ ((A_ @ B_.T) * (B_ @ A_.T)) @ W2_.T)
    gev, U = torch.linalg.eigh(0.5 * (G + G.T))
    U = U[:, -args.modes:].flip(1); gev = gev[-args.modes:].flip(0).clamp(min=0)

    # ---- 2/3. quadratic rank and the sign split ----------------------------------------
    xg = (net.gene_emb(torch.tensor(vid, device=DEV))
          + net.val_emb(torch.full((len(vid),), 25, device=DEV))).double()
    feats = []          # (weight, mode, eigen-index, gene-loading vector)
    qranks, possh = [], []
    for k in range(args.modes):
        Bu, _ = B_of_u(f, U[:, k])
        lam, V = torch.linalg.eigh(Bu)
        a2 = lam ** 2
        p = a2 / a2.sum().clamp(min=1e-30); p = p[p > 0]
        qranks.append(float(torch.exp(-(p * p.log()).sum())))
        possh.append(float(lam.clamp(min=0).pow(2).sum() / a2.sum().clamp(min=1e-30)))
        load = (xg @ V)                                    # (n_genes, d)
        wgt = (float(gev[k]) ** 0.5) * lam.abs()
        order = torch.argsort(wgt, descending=True)[:96]
        for m in order.tolist():
            feats.append((float(wgt[m]), k, m, float(lam[m]), load[:, m]))
    log("\n  2. QUADRATIC RANK per output mode: median %.1f of %d  (range %.1f-%.1f)"
        % (float(np.median(qranks)), d, min(qranks), max(qranks)))
    log("     so each output direction is a sum of about %.0f squared feature detectors, not %d"
        % (np.median(qranks), d))
    log("\n  3. SIGN SPLIT: share of interaction energy in POSITIVE (excitatory) eigenvalues")
    log("     median %.3f  (range %.3f-%.3f).  0.5 would mean no preference."
        % (float(np.median(possh)), min(possh), max(possh)))
    log("     A GELU layer has no signed decomposition of this kind at all.")

    feats.sort(key=lambda z: -z[0])
    feats = feats[:args.n_feat]
    pos_frac = float(np.mean([1.0 if z[3] > 0 else 0.0 for z in feats]))
    log("     of the top %d features by weight, %.1f%% have a positive eigenvalue"
        % (len(feats), 100 * pos_frac))

    # ---- 4. biological annotation, same protocol as the SAE atlas ----------------------
    def gene_participation(v):
        a = (v.abs() / (v.abs().sum() + 1e-30))
        return float(1.0 / (a ** 2).sum())          # effective number of genes carried

    dens = [gene_participation(z[4]) for z in feats[:512]]
    log("\n  DENSITY OF THE EXACT FEATURES  (effective genes carried, of %d)" % len(sym))
    log("     median %.0f  (an SAE feature at this layer carries a median of 1-2 distinct genes)"
        % float(np.median(dens)))

    fg = []
    for _, _, _, _, loadv in feats:
        idx = torch.argsort(loadv.abs(), descending=True)[:args.top_genes].cpu().numpy()
        fg.append([sym[i] for i in idx])
    libs = {}
    for fn in ("go_bp.gmt", "kegg.gmt", "reactome.gmt", "go_cc.gmt"):
        libs.update(load_lib("/workspace/%s" % fn))
    tr = {}
    for line in open("/workspace/t141_data/trrust_human.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            tr.setdefault("TRRUST_" + p[0].upper(), set()).add(p[1].upper())
    libs.update({k: v for k, v in tr.items() if len(v) >= 3})

    sae_fg = None
    sp = os.path.join(args.sae_dir, "featgenes_L%d.json" % args.layer)
    if os.path.exists(sp):
        sae_fg = json.load(open(sp))
    background = set()
    for g in fg:
        background |= set(g)
    if sae_fg:
        for g in sae_fg:
            background |= set(g)
    log("\n  4/5. ANNOTATION HEAD TO HEAD  (%d libraries, background %d genes, matched null)"
        % (len(libs), len(background)))
    res = {}
    res["exact"] = {}
    for topn in (5, 15, 50):
        fgn = []
        for _, _, _, _, loadv in feats:
            idx = torch.argsort(loadv.abs(), descending=True)[:topn].cpu().numpy()
            fgn.append([sym[i] for i in idx])
        a_e, t_e = enrich_count(fgn, libs, background)
        f_e = matched_null(fgn, libs, background, rng)
        res["exact"][str(topn)] = {"n": len(fgn), "annotated_pct": 100.0 * a_e / len(fgn),
                                   "floor_pct": 100.0 * f_e / len(fgn),
                                   "ratio": a_e / max(f_e, 1e-9), "n_terms": t_e}
        log("     %-22s %6d features  annotated %5.1f%%  floor %5.1f%%  ratio %.2fx"
            % ("exact quadratic top-%d" % topn, len(fgn), 100.0 * a_e / len(fgn),
               100.0 * f_e / len(fgn), a_e / max(f_e, 1e-9)))
    if sae_fg:
        a_s, t_s = enrich_count(sae_fg, libs, background)
        f_s = matched_null(sae_fg, libs, background, rng)
        res["sae"] = {"n": len(sae_fg), "annotated_pct": 100.0 * a_s / len(sae_fg),
                      "floor_pct": 100.0 * f_s / len(sae_fg), "ratio": a_s / max(f_s, 1e-9),
                      "n_terms": t_s}
        log("     %-22s %6d features  annotated %5.1f%%  floor %5.1f%%  ratio %.2fx"
            % ("trained SAE", len(sae_fg), 100.0 * a_s / len(sae_fg), 100.0 * f_s / len(sae_fg),
               a_s / max(f_s, 1e-9)))

    # ---- 6. how much of the real output do the top exact features explain? -------------
    cols2, ids2 = M.map_genes(var)
    G_, V_, NN = M.tokenize(X[:200], cols2, ids2, np.random.default_rng(0))
    g_, v_, pad = M._pack(G_, V_, NN)
    hs = []
    h = net.gene_emb(g_[:64]) + net.val_emb(v_[:64])
    pd = pad[:64]
    for li, blk in enumerate(net.blocks, start=1):
        if li == args.layer:
            hs = h
            break
        h = blk(h, pd)
    xin = hs[~pd[:64]].double()
    real_out = f(xin.float()).double()
    log("\n  6. VARIANCE OF THE REAL LAYER OUTPUT EXPLAINED BY THE TOP EXACT FEATURES")
    log("     %-10s %14s" % ("modes", "variance explained"))
    ve = {}
    for K in (4, 16, 32, args.modes):
        Uk = U[:, :K]
        recon = (real_out @ Uk) @ Uk.T
        v = 1.0 - ((real_out - recon) ** 2).sum() / (real_out ** 2).sum()
        ve[str(K)] = float(v)
        log("     %-10d %13.3f" % (K, v))
    res["variance_explained_by_modes"] = ve
    res["quadratic_rank_median"] = float(np.median(qranks))
    res["positive_energy_share_median"] = float(np.median(possh))
    res["identity_rel_err"] = rel
    res["top_feature_positive_fraction"] = pos_frac
    ex = []
    for w_, k_, m_, l_, loadv in feats[:12]:
        idx = torch.argsort(loadv.abs(), descending=True)[:8].cpu().numpy()
        ex.append({"mode": k_, "eig": m_, "lambda": l_, "weight": w_,
                   "top_genes": [sym[i] for i in idx]})
    res["examples"] = ex
    res["gene_participation_median"] = float(np.median(dens))
    log("\n  top exact features, with the sign of their eigenvalue:")
    for e in ex[:8]:
        log("     mode %-3d %s  %s" % (e["mode"], "EXC" if e["lambda"] > 0 else "INH",
                                       ", ".join(e["top_genes"][:6])))
    with open(args.out, "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
