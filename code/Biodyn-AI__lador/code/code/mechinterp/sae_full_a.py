"""
SAE paper replication for the tensor model -- STAGE A: the full atlas.

Replicates arXiv 2603.02952 (Kendiukhov, SAE feature atlases for Geneformer and scGPT) on our
314M tensor model. The earlier S1/S2 work covered 3 layers of 24 and one gene-set library; the
paper trains at EVERY layer and reports a dozen further analyses. This stage builds the artefacts
everything else needs.

WHAT THE PAPER REPORTS FOR ITS TWO MODELS (the numbers we are trying to match the shape of):
  Geneformer V2-316M : 18 layers, 4,608 features/layer, 82,525 features, VE 76.8-85.3%,
                       419 dead (0.5%), mean pairwise decoder cosine 0.033-0.040
  scGPT whole-human  : 12 layers, 2,048 features/layer, 24,527 features, VE 85.7-93.5%,
                       49 dead (0.2%), mean pairwise cosine 0.038-0.049

STAGE A PRODUCES, for every layer 0..24 of our 314M:
  - a trained TopK SAE (k=32, 4x overcomplete), WEIGHTS SAVED -- the earlier run trained them in
    memory and threw them away, which is why none of the downstream analyses could be run
  - variance explained, dead-feature count, mean pairwise decoder cosine
  - the top-50 genes per feature, needed for annotation
  - per-cell feature activations, needed for co-activation modules and cell-type enrichment
"""
import argparse, json, os, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
from sae_atlas import TopKSAE, train_sae, feature_top_genes  # noqa: E402

DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def all_layer_activations(M, X, var, n_cells, bs=16):
    """One forward pass; keep every layer's hidden states on the CPU in fp16."""
    cols, ids = M.map_genes(var)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    nL = len(net.blocks)
    store = {L: [] for L in range(nL + 1)}
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        store[0].append(h.half().cpu())
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            store[li].append(h.half().cpu())
    return {L: torch.cat(v_) for L, v_ in store.items()}, g, v, pad


@torch.no_grad()
def decoder_cosine(sae, n=2000, seed=0):
    """Mean pairwise cosine between decoder directions -- the paper's quasi-orthogonality number."""
    W = torch.nn.functional.normalize(sae.W_dec.weight, dim=0)     # (d, d_sae)
    g = torch.Generator(device=W.device).manual_seed(seed)
    idx = torch.randperm(W.shape[1], generator=g, device=W.device)[:n]
    S = (W[:, idx].T @ W[:, idx]).abs()
    S.fill_diagonal_(0)
    k = S.shape[0]
    return float(S.sum() / (k * (k - 1)))


@torch.no_grad()
def percell_activation(sae, mu, A, real, bs=8):
    """Mean feature activation per cell -- the unit for modules and cell-type enrichment."""
    out = []
    for i in range(0, A.shape[0], bs):
        a = A[i:i + bs].to(DEV).float()
        B, P, d = a.shape
        code = sae.encode(a.reshape(B * P, d), mu).view(B, P, -1)
        m = real[i:i + bs].float().unsqueeze(-1).to(DEV)
        out.append(((code * m).sum(1) / m.sum(1).clamp(min=1)).half().cpu())
    return torch.cat(out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--cells", type=int, default=2000)
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--outdir", default="/workspace/sae_atlas_full")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    os.makedirs(args.outdir, exist_ok=True)
    t0 = time.time()

    log("=" * 100)
    log("SAE paper replication -- STAGE A: full atlas across every layer")
    log("=" * 100)
    X, y, b, var = load("/workspace/data/immune.h5ad", args.cells + 500)
    M = E.Scratch(args.ckpt, "saeA", layer=-1)
    H, g, v, pad = all_layer_activations(M, X, var, args.cells)
    real = ~pad
    nL = len(M.net.blocks)
    log("  layers 0..%d, %d cells, %d real positions"
        % (nL, args.cells, int(real.sum())))

    id2sym = {int(i): str(var[c]).upper() for c, i in zip(*M.map_genes(var))}
    gene_ids = g[real].cpu().numpy()
    labels = np.asarray(y[:args.cells])
    np.save(os.path.join(args.outdir, "cell_labels.npy"), labels)

    summary = {}
    for L in range(nL + 1):
        A = H[L][real.cpu()].float().numpy()
        sae, mu, st = train_sae(A, 4 * A.shape[1], k=32, steps=args.steps)
        cos = decoder_cosine(sae)
        fg = feature_top_genes(sae, mu, A, gene_ids, id2sym, top_n=50)
        pc = percell_activation(sae, mu, H[L], real)
        torch.save({"W_enc": sae.W_enc.state_dict(), "W_dec": sae.W_dec.state_dict(),
                    "mu": mu.cpu(), "k": sae.k, "d_sae": sae.d_sae},
                   os.path.join(args.outdir, "sae_L%d.pt" % L))
        np.save(os.path.join(args.outdir, "percell_L%d.npy" % L), pc.numpy())
        with open(os.path.join(args.outdir, "featgenes_L%d.json" % L), "w") as fh:
            json.dump(fg, fh)
        summary["L%d" % L] = {"var_explained": float(st["var_explained"]),
                              "dead_pct": float(st["dead_pct"]),
                              "mean_pairwise_cosine": cos,
                              "d_sae": int(sae.d_sae),
                              "median_genes_per_feature": float(np.median([len(set(x)) for x in fg])),
                              "mean_genes_per_feature": float(np.mean([len(set(x)) for x in fg]))}
        log("  L%-2d  VE %5.1f%%  dead %5.1f%%  pairwise cos %.4f  genes/feature median %.0f mean %.1f  (%.1f min)"
            % (L, 100 * st["var_explained"], st["dead_pct"], cos,
               summary["L%d" % L]["median_genes_per_feature"],
               summary["L%d" % L]["mean_genes_per_feature"], (time.time() - t0) / 60))
        del A
        torch.cuda.empty_cache()

    ve = [v_["var_explained"] for v_ in summary.values()]
    dd = [v_["dead_pct"] for v_ in summary.values()]
    cc = [v_["mean_pairwise_cosine"] for v_ in summary.values()]
    tot = sum(v_["d_sae"] for v_ in summary.values())
    log("\n  TOTALS: %d features across %d layers" % (tot, nL + 1))
    log("  variance explained %.1f%%-%.1f%%   (paper: Geneformer 76.8-85.3, scGPT 85.7-93.5)"
        % (100 * min(ve), 100 * max(ve)))
    log("  dead features      %.1f%%-%.1f%%   (paper: Geneformer 0.5%%, scGPT 0.2%%)"
        % (min(dd), max(dd)))
    log("  pairwise cosine    %.4f-%.4f  (paper: Geneformer .033-.040, scGPT .038-.049)"
        % (min(cc), max(cc)))
    summary["_totals"] = {"n_features": tot, "n_layers": nL + 1,
                          "ve_range": [min(ve), max(ve)], "dead_range": [min(dd), max(dd)],
                          "cosine_range": [min(cc), max(cc)]}
    with open(os.path.join(args.outdir, "stageA_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    log("\nwrote %s  (%.1f min)" % (args.outdir, (time.time() - t0) / 60))
