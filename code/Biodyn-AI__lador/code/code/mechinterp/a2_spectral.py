"""A2 -- spectral geometry: how the representation collapses with depth, for all three models.

One of the named gaps. `pipelines/residual-stream-spectral-geometry.md` asks where in depth the
representation stops being useful, measured as the collapse of its spectrum. The MaxToki reference
run reports effective rank falling 561 -> 94 across depth.

WHAT IS COMPUTED. Per layer, average the hidden state for each gene across the cells it appears in,
giving a (genes x width) matrix, then take its singular values and report three things:

  effective rank      exp(entropy of the normalised singular value spectrum) -- how many directions
                      are really in use, as opposed to how many exist
  participation ratio (sum s^2)^2 / sum s^4 -- the same idea, different weighting
  SV1 fraction        share of variance in the single largest direction

ONE CONFOUND THAT WOULD OTHERWISE FAKE THE RESULT, and it is ours specifically. Our `Block` returns
`norm2(...)`, so every tap is already row-centred and scaled. Geneformer and scGPT tap an
unnormalised residual stream, where a large shared mean direction accumulates with depth and
dominates the spectrum. Reporting a flatter collapse for our model and calling it "our model does
not over-compress" would be a statement about where the LayerNorm sits, not about the model.

So every spectrum is computed TWICE -- raw, and with each row standardised -- for all three models,
and both are printed. Only the standardised comparison is meaningful across architectures.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


def spectrum_stats(Mx, standardise):
    A = Mx.astype(np.float64)
    if standardise:
        mu = A.mean(1, keepdims=True); sd = A.std(1, keepdims=True) + 1e-9
        A = (A - mu) / sd
    A = A - A.mean(0)
    s = np.linalg.svd(A, compute_uv=False)
    s2 = s ** 2
    p = s2 / max(s2.sum(), 1e-12)
    p = p[p > 0]
    eff_rank = float(np.exp(-(p * np.log(p)).sum()))
    pr = float(s2.sum() ** 2 / (s2 ** 2).sum())
    return {"eff_rank": eff_rank, "participation_ratio": pr, "sv1_frac": float(p[0])}


@torch.no_grad()
def per_gene_means(dump_fn, M, X, var, layers, n_cells):
    acts, gene_ids = dump_fn(M, X, var, layers, n_cells)
    out = {}
    uq = np.unique(gene_ids)
    idx = {int(g): i for i, g in enumerate(uq)}
    for L, A in acts.items():
        S = np.zeros((len(uq), A.shape[1]), np.float64)
        C = np.zeros(len(uq))
        for i in range(0, len(A), 200000):
            gb = gene_ids[i:i + 200000]
            ab = A[i:i + 200000].astype(np.float64)
            np.add.at(S, [idx[int(g)] for g in gb], ab)
            np.add.at(C, [idx[int(g)] for g in gb], 1)
        keep = C >= 20
        out[L] = S[keep] / C[keep, None]
    return out


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    from sae_atlas import dump_activations
    from sae_compare import dump_scgpt, dump_geneformer
    t0 = time.time()
    log("=" * 100)
    log("A2 -- spectral geometry across depth, ours vs scGPT vs Geneformer")
    log("  every spectrum computed RAW and ROW-STANDARDISED; only the standardised one is")
    log("  comparable across models, because our taps are post-LayerNorm and theirs are not")
    log("=" * 100)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)

    jobs = [("ours_314M", lambda: E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "a2", layer=-1),
             dump_activations, [0, 4, 8, 10, 14, 18, 24]),
            ("scgpt", lambda: E.ScGPT(layer=-1), dump_scgpt, [0, 2, 4, 6, 8, 10, 12]),
            ("geneformer", lambda: E.Geneformer(layer=-1), dump_geneformer, [0, 2, 4, 6, 8, 10, 12])]
    rep = {}
    for nm, mk, dump, layers in jobs:
        M = mk()
        pg = per_gene_means(dump, M, X, var, layers, 600)
        del M; torch.cuda.empty_cache()
        rep[nm] = {}
        log("\n  %s   (%d genes, width %d)" % (nm, list(pg.values())[0].shape[0],
                                               list(pg.values())[0].shape[1]))
        log("    layer :" + "".join("%9d" % L for L in layers))
        for tag, std in (("raw", False), ("standardised", True)):
            er, pr, sv = [], [], []
            for L in layers:
                st = spectrum_stats(pg[L], std)
                rep[nm].setdefault(str(L), {})[tag] = st
                er.append(st["eff_rank"]); pr.append(st["participation_ratio"])
                sv.append(st["sv1_frac"])
            log("    %-12s eff rank :" % tag + "".join("%9.1f" % x for x in er))
            log("    %-12s SV1 frac :" % tag + "".join("%9.3f" % x for x in sv))
        del pg
    log("\n  MaxToki reference from the battery: effective rank 561 -> 94 across depth.")
    json.dump(rep, open("/workspace/out/a2_spectral.json", "w"), indent=1)
    log("\nwrote /workspace/out/a2_spectral.json  (%.1f min)" % ((time.time() - t0) / 60))
