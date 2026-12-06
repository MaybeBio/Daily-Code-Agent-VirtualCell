"""S2 -- the same SAE protocol on scGPT and Geneformer. Are gene-detector features ours alone?

S1 found that at the layers that matter our SAE features are gene detectors: median 1 distinct gene
per feature, 83-92% with too few genes to test for pathway enrichment, annotation barely clearing
its own matched-null floor. Only layer 24 -- 65.7% dead and the worst readout in the whole sweep --
produced program-like features.

That number means nothing without a comparison run the same way. The published references
(MaxToki-217M L5 67.8% annotated, Geneformer 52.4%) report no matched-null floor and do not say
whether their enrichment background was the genes actually present or the whole transcriptome. If
the background was the transcriptome, those rates are inflated by abundance and are not comparable
to ours at all.

So: identical TopK SAE (k=32, 4x overcomplete), identical position count, identical annotation with
the same Reactome library, the same present-genes-only background, and the same distinct-gene-count
matched null -- on scGPT and Geneformer.

ONE CONFOUND THAT CANNOT BE REMOVED, ONLY REPORTED. The three models read a different number of
genes per cell: ours 512, scGPT 1,200, Geneformer 2,048. A model that sees more genes per cell has
more chance for a feature to span several of them. So "distinct genes per feature" is reported both
raw and as a fraction of the model's own row length, and the row lengths are printed next to every
number.
"""
import argparse, json, os, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from sae_atlas import TopKSAE, train_sae, feature_top_genes, enrich, uniq_counts
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def dump_scgpt(S, X, var, layers, n_cells, bs=16):
    import torch.nn.functional as F
    cols, ids = S.map_genes(var)
    rng = np.random.default_rng(0)
    G, V, Mk = S.tokenize(X[:n_cells], cols, ids, rng)
    g = torch.from_numpy(G).to(DEV); v = torch.from_numpy(V).to(DEV)
    m = torch.from_numpy(Mk).to(DEV)
    acts = {L: [] for L in layers}; gene_at = []
    f0 = S.flag(torch.zeros(1, dtype=torch.long, device=DEV))[0]
    for i in range(0, g.shape[0], bs):
        gg, vv, mm = g[i:i + bs], v[i:i + bs], m[i:i + bs]
        with torch.autocast("cuda", torch.bfloat16):
            x = (S.enc_norm(S.gene_emb(gg))
                 + S.vnorm(S.v2(F.relu(S.v1(vv.unsqueeze(-1))))) + f0)
            if 0 in acts:
                acts[0].append(x[mm].float().cpu().numpy().astype(np.float16))
            for li, blk in enumerate(S.blocks, start=1):
                x = blk(x, ~mm)
                if li in acts:
                    acts[li].append(x[mm].float().cpu().numpy().astype(np.float16))
        gene_at.append(gg[mm].cpu().numpy())
    return {L: np.concatenate(a) for L, a in acts.items()}, np.concatenate(gene_at)


@torch.no_grad()
def dump_geneformer(GF, X, var, layers, n_cells, bs=8):
    cols, toks, meds = GF.map_genes(var)
    acts = {L: [] for L in layers}; gene_at = []
    for i in range(0, min(n_cells, X.shape[0]), bs):
        ids_, att = GF.tokenize(X[i:i + bs], cols, toks, meds)
        g = torch.from_numpy(ids_).to(DEV); a = torch.from_numpy(att).to(DEV)
        with torch.autocast("cuda", torch.bfloat16):
            hs = GF.net(input_ids=g, attention_mask=a, output_hidden_states=True).hidden_states
        mm = a.bool()
        for L in layers:
            acts[L].append(hs[L][mm].float().cpu().numpy().astype(np.float16))
        gene_at.append(g[mm].cpu().numpy())
    return {L: np.concatenate(a) for L, a in acts.items()}, np.concatenate(gene_at)


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", type=int, default=1200)
    ap.add_argument("--max-pos", type=int, default=1024000)
    ap.add_argument("--out", default="/workspace/out/sae_compare.json")
    args = ap.parse_args()

    t0 = time.time()
    log("=" * 104)
    log("S2 -- identical SAE + matched-null annotation on scGPT and Geneformer")
    log("=" * 104)
    X, y, b, var = load("/workspace/data/immune.h5ad", 8000)

    gsp = "/workspace/reactome.gmt"
    gene_sets = {}
    for line in open(gsp):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            gene_sets[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())

    rep = {}
    jobs = [("scgpt", lambda: E.ScGPT(layer=-1), dump_scgpt, [0, 6, 12], 1200),
            ("geneformer", lambda: E.Geneformer(layer=-1), dump_geneformer, [0, 6, 12], 2048)]
    for nm, mk, dump, layers, rowlen in jobs:
        M = mk()
        if nm == "geneformer":
            cols, toks, meds = M.map_genes(var)
            id2sym = {int(t): str(var[c]).upper() for c, t in zip(cols, toks)}
        else:
            cols, ids = M.map_genes(var)
            id2sym = {int(i): str(var[c]).upper() for c, i in zip(cols, ids)}
        acts, gene_ids = dump(M, X, var, layers, args.cells)
        n = min(len(gene_ids), args.max_pos)
        gene_ids = gene_ids[:n]
        acts = {L: a[:n] for L, a in acts.items()}
        bg = sorted({id2sym[int(g)] for g in set(gene_ids.tolist()) if int(g) in id2sym})
        log("\n  %s: %s positions, %d distinct genes present, %d genes per cell"
            % (nm, f"{n:,}", len(bg), rowlen))
        del M; torch.cuda.empty_cache()
        rng = np.random.default_rng(0)
        rep[nm] = {"row_length": rowlen, "background": len(bg), "layers": {}}
        for L in layers:
            A = acts[L]
            sae, mu, st = train_sae(A, 4 * A.shape[1], k=32)
            fg = feature_top_genes(sae, mu, A, gene_ids, id2sym)
            uq = uniq_counts(fg, bg)
            real, _ = enrich(fg, gene_sets, bg)
            shuf = [list(rng.choice(bg, c, replace=False)) if c > 0 else [] for c in uq]
            null, _ = enrich(shuf, gene_sets, bg)
            rep[nm]["layers"][str(L)] = {"sae": st, "annotation": real, "null": null,
                                         "uniq_median": float(np.median(uq)),
                                         "uniq_mean": float(uq.mean()),
                                         "frac_under3": float((uq < 3).mean())}
            log("    L%-3d VE %.1f%%  dead %.1f%%  distinct genes/feature median %.0f mean %.1f "
                "(%.0f%% untestable)  annotated %.1f%% vs floor %.1f%%"
                % (L, 100 * st["var_explained"], st["dead_pct"], np.median(uq), uq.mean(),
                   100 * (uq < 3).mean(), 100 * real["rate"], 100 * null["rate"]))
            del sae; torch.cuda.empty_cache()
        del acts

    log("\n  OURS, same protocol (from S1, 512 genes per cell):")
    log("    L0   VE 96.5%  dead  0.0%  median 1  mean 2.1  (92% untestable)  1.7% vs floor 1.1%")
    log("    L10  VE 94.7%  dead  0.3%  median 1  mean 2.3  (83% untestable)  4.1% vs floor 1.4%")
    log("    L24  VE 99.9%  dead 65.7%  median 2  mean 9.5  (57% untestable) 25.6% vs floor 7.8%")
    json.dump(rep, open(args.out, "w"), indent=1)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
