"""T4 -- can a weights-only quantity predict WHERE the model stops being useful?

This is the strongest remaining candidate for a positive result, and the prediction is registered
here BEFORE the numbers are looked at.

THE INDEPENDENT BEHAVIOURAL FACT, measured earlier and not by this script. Sweeping every layer as
a frozen cell representation and probing cell type on held-out batches gave a clear best layer per
model, and a collapse above it:

    1.13B      best layer  4 of 24   (0.8314, last layer 0.5361)
    314M       best layer 10 of 24   (0.8632, last layer 0.5411)
    52M@1M     best layer  2 of  8   (0.8210, last layer 0.6629)
    52M@3M     best layer  3 of  8   (0.8065, last layer 0.6196)

THE WEIGHTS-ONLY QUANTITY. Prior work in this project found that the interaction energy rotates out
of gene-token space into a single cell-summary direction as depth increases -- rank 1 of 60,697
from layer 7 on, |cos| 0.80 by layer 11. If that rotation is what destroys the representation, then
a quantity computed from weights alone should mark the same depth.

Per layer, from weights only, on a fixed gene panel:
    rank1_share   largest eigenvalue / sum of |eigenvalues| of the symmetrised influence matrix.
                  High = one direction dominates the interaction.
    cos_uniform   |cos| between the top eigenvector and the uniform vector. High = that dominant
                  direction is the cell summary rather than anything gene-specific.
    eig_pr        participation ratio of the eigenvalue spectrum -- how many directions are in use.

REGISTERED PREDICTION. The best readout layer sits at or just BELOW the depth where cos_uniform
rises sharply and eig_pr collapses. If the hinge lands at a different depth in every model, or does
not move with depth at all, the prediction fails and this line is dropped.

FALSIFIER. If the layer of maximum cos_uniform is uncorrelated with the known best layer across the
four models, there is no weights-only predictor here.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"
G1 = "/workspace/gen1"
BEST = {"314M": 10, "1p13B": 4, "52M@1M": 2, "52M@3M": 3}     # measured independently


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def per_layer_influence(M, panel_ids, mean_bin):
    """One gene-by-gene influence matrix per layer, from weights only."""
    net = M.net
    E = net.gene_emb.weight[torch.as_tensor(panel_ids, device=DEV)]
    vb = net.val_emb.weight[mean_bin]
    X = (E + vb[None, :]).float()
    P = X.shape[0]
    mats = []
    for blk in net.blocks:
        at = blk.attn
        h, dh = at.h, at.dh
        q = at.Wq(X).view(P, h, dh).transpose(0, 1)
        k = at.Wk(X).view(P, h, dh).transpose(0, 1)
        v = at.Wv(X).view(P, h, dh).transpose(0, 1)
        s = (q @ k.transpose(-2, -1)) / np.sqrt(dh)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        ov = at.Wo.weight.view(at.d, h, dh).permute(1, 2, 0)
        wn = torch.linalg.vector_norm(v @ ov, dim=-1)
        mats.append((a * wn[:, None, :]).sum(0).cpu().numpy())
    return mats


def layer_stats(Aq):
    As = (Aq + Aq.T) / 2
    w, V = np.linalg.eigh(As)
    o = np.argsort(-np.abs(w))
    w, V = w[o], V[:, o]
    aw = np.abs(w)
    u = np.ones(As.shape[0]) / np.sqrt(As.shape[0])
    return {"rank1_share": float(aw[0] / aw.sum()),
            "cos_uniform": float(abs(V[:, 0] @ u)),
            "eig_pr": float(aw.sum() ** 2 / (aw ** 2).sum())}


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 100)
    log("T4 -- does a weights-only depth signature mark the layer where usefulness collapses?")
    log("   registered prediction: best readout layer sits at or just below the cos_uniform rise")
    log("=" * 100)
    X, y, b, var = load("/workspace/data/immune.h5ad", 3000)

    CK = [("314M", G1 + "/scratch_bilinear_314M.pt"),
          ("1p13B", "/workspace/gen2/scratch_bilinear_1p13B.pt"),
          ("52M@1M", G1 + "/scratch_bilinear_1M.pt"),
          ("52M@3M", G1 + "/scratch_bilinear_3M.pt")]

    M0 = E.Scratch(CK[0][1], "tmp", layer=10)
    cols, ids = M0.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]
    del M0; torch.cuda.empty_cache()

    out = {}
    for nm, ck in CK:
        M = E.Scratch(ck, nm, layer=-1)
        c2, i2 = M.map_genes(var)
        s2v = {str(var[c]): int(i) for c, i in zip(c2, i2)}
        pid = [s2v[s] for s in panel_sym if s in s2v]
        mats = per_layer_influence(M, pid, int(round(M.N_BINS / 2)))
        st = [layer_stats(A) for A in mats]
        nl = len(st)
        cu = np.array([x["cos_uniform"] for x in st])
        pr = np.array([x["eig_pr"] for x in st])
        # hinge = the layer with the biggest jump in cos_uniform
        hinge = int(np.argmax(np.diff(cu)) + 1) if nl > 1 else 0
        peak = int(np.argmax(cu) + 1)
        out[nm] = {"n_layers": nl, "cos_uniform": cu.tolist(), "eig_pr": pr.tolist(),
                   "rank1": [x["rank1_share"] for x in st],
                   "hinge_layer": hinge, "peak_cos_layer": peak, "best_readout_layer": BEST[nm]}
        log("\n  %s  (%d layers)   best readout layer (measured independently) = %d"
            % (nm, nl, BEST[nm]))
        log("    layer : " + " ".join("%5d" % (i + 1) for i in range(nl))[:150])
        log("    cos_u : " + " ".join("%5.2f" % x for x in cu)[:150])
        log("    eig_pr: " + " ".join("%5.1f" % x for x in pr)[:150])
        log("    -> biggest cos_uniform jump at layer %d, max at layer %d" % (hinge, peak))
        del M; torch.cuda.empty_cache()

    from scipy.stats import spearmanr
    names = list(out)
    bl = [out[n]["best_readout_layer"] for n in names]
    hg = [out[n]["hinge_layer"] for n in names]
    pk = [out[n]["peak_cos_layer"] for n in names]
    log("\n  ACROSS THE FOUR MODELS")
    log("    best readout layer : %s" % bl)
    log("    hinge layer        : %s   rho = %+.3f" % (hg, spearmanr(bl, hg).correlation))
    log("    peak cos_u layer   : %s   rho = %+.3f" % (pk, spearmanr(bl, pk).correlation))
    log("\n    n = 4, so a correlation here is suggestive at best and cannot carry a claim on its own.")
    out["summary"] = {"best": bl, "hinge": hg, "peak": pk,
                      "rho_hinge": float(spearmanr(bl, hg).correlation),
                      "rho_peak": float(spearmanr(bl, pk).correlation)}
    json.dump(out, open("/workspace/out/t4_depth.json", "w"), indent=1)
    log("\nwrote /workspace/out/t4_depth.json  (%.1f min)" % ((time.time() - t0) / 60))
