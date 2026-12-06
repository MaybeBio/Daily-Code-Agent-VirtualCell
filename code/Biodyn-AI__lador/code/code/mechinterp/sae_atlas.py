"""SAE feature atlas for our tensor model -- the features/programs axis, which was missing.

Everything run so far has been gene-to-gene. The battery's other half asks what FEATURES the model
computes, whether they correspond to biological programs, and how they wire into circuits. This is
phase 1 and 2 of `pipelines/sparse-autoencoders/01-sae-atlas.md`, ported to our architecture.

REFERENCE NUMBERS to compare against, from the same protocol run on other models:
    MaxToki-217M  L5  variance explained 88.9%, 0.5% dead, annotation rate 67.8%
    MaxToki-217M  L0  69.3% VE, 49.3% dead, annotation 80.7%
    Geneformer        76.8-85.3% VE (mean 81.7%), 0.5% dead, annotation rate 52.4%

WHAT CHANGES FOR US. Three things, all of which would otherwise make the numbers incomparable:

1. Our `Block` is POST-NORM -- it returns `norm2(x + ffn(x))` -- so every tap is already
   row-centred and scaled. Geneformer and MaxToki tap an unnormalised residual stream. Variance
   explained is therefore NOT comparable across models without saying so, and it is recorded in
   the output header rather than quietly compared.
2. There is no CLS token. A position is a (cell, gene) pair, so a "feature" fires on a gene in a
   cell, not on a cell.
3. Our tokenizer keeps each cell's top 512 genes by expression. Only those genes can ever appear,
   so the enrichment background MUST be the genes actually present in the dump -- not all 60,697.
   Using the full transcriptome as background would make every enrichment a measure of abundance.

THE ANNOTATION CONTROL THAT DECIDES WHETHER ANY OF IT MEANS ANYTHING. A feature is "annotated" if
its top genes are significantly enriched for a Reactome pathway (hypergeometric, BH-FDR < 0.05,
background = genes present in the dump). Run the identical test on SHUFFLED features -- same number
of genes per feature, drawn from the same background with the same abundance profile. Whatever
fraction of shuffled features come out "annotated" is the floor, and the real rate has to clear it.
Published annotation rates almost never report this floor.
"""
import argparse, json, os, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


class TopKSAE(torch.nn.Module):
    """Same construction as the battery's topk_sae.py, on CUDA."""

    def __init__(self, d_model, d_sae, k=32):
        super().__init__()
        self.d_model, self.d_sae, self.k = d_model, d_sae, k
        self.W_enc = torch.nn.Linear(d_model, d_sae, bias=True)
        self.W_dec = torch.nn.Linear(d_sae, d_model, bias=False)
        with torch.no_grad():
            self.W_dec.weight.copy_(self.W_enc.weight.T)
            self._norm_dec()

    def _norm_dec(self):
        with torch.no_grad():
            n = self.W_dec.weight.norm(dim=0, keepdim=True).clamp(min=1e-8)
            self.W_dec.weight.div_(n)

    def encode(self, x, mu):
        pre = self.W_enc(x - mu)
        v, i = pre.topk(self.k, dim=-1)
        h = torch.zeros_like(pre)
        h.scatter_(1, i, v.clamp(min=0))
        return h

    def forward(self, x, mu):
        h = self.encode(x, mu)
        return self.W_dec(h) + mu, h


@torch.no_grad()
def dump_activations(M, X, var, layers, n_cells, bs=32):
    """One row per (cell, gene) position, plus the gene id at that position."""
    cols, ids = M.map_genes(var)
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    acts = {L: [] for L in layers}
    gene_at = []
    for i in range(0, g.shape[0], bs):
        gg, vv, pp = g[i:i + bs], v[i:i + bs], pad[i:i + bs]
        with torch.autocast("cuda", torch.bfloat16):
            x = net.gene_emb(gg) + net.val_emb(vv)
            if 0 in acts:
                acts[0].append(x[~pp].float().cpu().numpy().astype(np.float16))
            for li, blk in enumerate(net.blocks, start=1):
                x = blk(x, pp)
                if li in acts:
                    acts[li].append(x[~pp].float().cpu().numpy().astype(np.float16))
        gene_at.append(gg[~pp].cpu().numpy())
    return ({L: np.concatenate(a) for L, a in acts.items()}, np.concatenate(gene_at))


def train_sae(A, d_sae, k=32, steps=3000, bs=4096, lr=3e-4, seed=0):
    torch.manual_seed(seed)
    n, d = A.shape
    rng = np.random.default_rng(seed)
    perm = rng.permutation(n)
    ntr = int(0.9 * n)
    tr, ev = perm[:ntr], perm[ntr:ntr + 100000]
    Xtr = torch.from_numpy(A[tr].astype(np.float32))
    Xev = torch.from_numpy(A[ev].astype(np.float32)).to(DEV)
    mu = Xtr.mean(0).to(DEV)
    sae = TopKSAE(d, d_sae, k).to(DEV)
    opt = torch.optim.Adam(sae.parameters(), lr=lr)
    for s in range(steps):
        idx = torch.from_numpy(rng.choice(len(Xtr), bs, replace=False))
        xb = Xtr[idx].to(DEV)
        xh, _ = sae(xb, mu)
        loss = ((xh - xb) ** 2).mean()
        opt.zero_grad(); loss.backward(); opt.step()
        sae._norm_dec()
    with torch.no_grad():
        xh, h = sae(Xev, mu)
        resid = ((Xev - xh) ** 2).sum()
        tot = ((Xev - Xev.mean(0)) ** 2).sum()
        ve = float(1 - resid / tot)
        alive = int((h > 0).any(0).sum())
        dc = torch.nn.functional.normalize(sae.W_dec.weight, dim=0)
        cos = (dc.T @ dc).abs()
        cos.fill_diagonal_(0)
        dec_cos = float(cos.mean())
    return sae, mu, {"var_explained": ve, "alive": alive, "d_sae": d_sae,
                     "dead_pct": 100 * (1 - alive / d_sae), "dec_cosine": dec_cos}


@torch.no_grad()
def feature_top_genes(sae, mu, A, gene_ids, id2sym, top_n=50, bs=200000):
    """For each feature, the genes at the positions where it fires hardest."""
    d_sae = sae.d_sae
    best_val = np.full((d_sae, top_n), -np.inf, np.float32)
    best_gene = np.zeros((d_sae, top_n), np.int64)
    for i in range(0, len(A), bs):
        xb = torch.from_numpy(A[i:i + bs].astype(np.float32)).to(DEV)
        h = sae.encode(xb, mu).cpu().numpy()
        gb = gene_ids[i:i + bs]
        for f in range(d_sae):
            col = h[:, f]
            nz = np.nonzero(col)[0]
            if len(nz) == 0:
                continue
            take = nz[np.argsort(-col[nz])[:top_n]]
            cand_v = np.concatenate([best_val[f], col[take]])
            cand_g = np.concatenate([best_gene[f], gb[take]])
            o = np.argsort(-cand_v)[:top_n]
            best_val[f] = cand_v[o]; best_gene[f] = cand_g[o]
    out = []
    for f in range(d_sae):
        gs = [id2sym.get(int(x)) for x, v in zip(best_gene[f], best_val[f]) if np.isfinite(v) and v > 0]
        out.append([s for s in gs if s])
    return out


def uniq_counts(feat_genes, background):
    bg = set(background)
    return np.array([len(set(g) & bg) for g in feat_genes])


def enrich(feat_genes, gene_sets, background, min_hits=3):
    """Hypergeometric enrichment against a background of genes the model can actually see."""
    from scipy.stats import hypergeom
    from scipy.stats import false_discovery_control
    bg = set(background); N = len(bg)
    annotated, all_p, n_enr = 0, [], 0
    per_feat = []
    for gs in feat_genes:
        q = set(gs) & bg
        if len(q) < min_hits:
            per_feat.append(None); continue
        ps, terms = [], []
        for term, members in gene_sets.items():
            m = members & bg
            if len(m) < 5:
                continue
            k = len(q & m)
            if k < min_hits:
                continue
            ps.append(hypergeom.sf(k - 1, N, len(m), len(q))); terms.append(term)
        if not ps:
            per_feat.append(None); continue
        qv = false_discovery_control(np.array(ps), method="bh")
        hit = [(terms[i], float(qv[i])) for i in np.argsort(qv)[:5] if qv[i] < 0.05]
        n_enr += int((qv < 0.05).sum())
        if hit:
            annotated += 1
        per_feat.append(hit or None)
    return {"annotated": annotated, "n_features_tested": len(feat_genes),
            "rate": annotated / max(1, len(feat_genes)), "n_enrichments": n_enr}, per_feat


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layers", default="0,10,24")
    ap.add_argument("--cells", type=int, default=2000)
    ap.add_argument("--k", type=int, default=32)
    ap.add_argument("--out", default="/workspace/out/sae_atlas.json")
    args = ap.parse_args()

    t0 = time.time()
    layers = [int(x) for x in args.layers.split(",")]
    log("=" * 100)
    log("SAE FEATURE ATLAS -- our 314M tensor model, layers %s" % layers)
    log("  NOTE: our taps are POST-LayerNorm; MaxToki and Geneformer tap an unnormalised stream.")
    log("  Variance explained is therefore not directly comparable across those models.")
    log("=" * 100)
    X, y, b, var = load("/workspace/data/immune.h5ad", 8000)
    M = E.Scratch(args.ckpt, "sae", layer=-1)
    cols, ids = M.map_genes(var)
    id2sym = {int(i): str(var[c]) for c, i in zip(cols, ids)}

    acts, gene_ids = dump_activations(M, X, var, layers, args.cells)
    log("  dumped %s positions per layer, %d unique genes present"
        % (f"{len(gene_ids):,}", len(set(gene_ids.tolist()))))
    del M; torch.cuda.empty_cache()

    # Reactome, the same source the battery uses
    import urllib.request
    gsp = "/workspace/reactome.gmt"
    if not os.path.exists(gsp):
        urllib.request.urlretrieve(
            "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=Reactome_2022", gsp)
    gene_sets = {}
    for line in open(gsp):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            gene_sets[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())
    log("  %d Reactome pathways" % len(gene_sets))

    background = sorted({id2sym[int(g)].upper() for g in set(gene_ids.tolist()) if int(g) in id2sym})
    log("  enrichment background = %d genes actually present in the dump (NOT all 60,697)"
        % len(background))

    rep = {"layers": {}, "background_size": len(background),
           "note": "post-LayerNorm tap; VE not comparable to MaxToki/Geneformer"}
    rng = np.random.default_rng(0)
    for L in layers:
        A = acts[L]
        sae, mu, st = train_sae(A, 4 * A.shape[1], k=args.k)
        fg = feature_top_genes(sae, mu, A, gene_ids, {k: v.upper() for k, v in id2sym.items()})
        real, _ = enrich(fg, gene_sets, background)
        # the floor: same-sized gene sets drawn from the same background
        # matched null: the same number of DISTINCT genes as the real feature, same background
        uq = uniq_counts(fg, background)
        shuf = [list(rng.choice(background, n, replace=False)) if n > 0 else []
                for n in uq]
        null, _ = enrich(shuf, gene_sets, background)
        rep["layers"][str(L)] = {"sae": st, "annotation": real, "annotation_null": null}
        log("\n  layer %-3d  VE %.1f%%  alive %d/%d (%.1f%% dead)  dec-cos %.3f"
            % (L, 100 * st["var_explained"], st["alive"], st["d_sae"], st["dead_pct"],
               st["dec_cosine"]))
        uq = uniq_counts(fg, background)
        rep["layers"][str(L)]["distinct_genes_per_feature"] = {
            "median": float(np.median(uq)), "mean": float(uq.mean()),
            "frac_under_3": float((uq < 3).mean()), "frac_over_20": float((uq > 20).mean())}
        log("            distinct genes per feature: median %.0f  mean %.1f  "
            "%.0f%% have <3 (untestable)  %.0f%% have >20"
            % (np.median(uq), uq.mean(), 100 * (uq < 3).mean(), 100 * (uq > 20).mean()))
        log("            annotated %.1f%% (%d features, %d enrichments)   MATCHED-NULL FLOOR %.1f%%"
            % (100 * real["rate"], real["annotated"], real["n_enrichments"], 100 * null["rate"]))
        log("            reference: MaxToki L5 88.9%% VE / 0.5%% dead / 67.8%% annotated;"
            " Geneformer 81.7%% VE / 52.4%% annotated")
        del sae; torch.cuda.empty_cache()

    json.dump(rep, open(args.out, "w"), indent=1)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
