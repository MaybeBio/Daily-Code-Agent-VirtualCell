"""C2 -- causal circuit tracing between SAE features. Is FEATURE-level structure readable?

The last big named gap. Everything so far asked whether GENE-to-GENE structure is readable, and the
answer was no. This asks the same question one level up: if you ablate a feature at one layer, does
it have a clean, specific effect on features at a later layer? That is what
`pipelines/sparse-autoencoders/02-causal-circuit-tracing.md` builds, and the MaxToki reference run
reports 2.14M causal edges.

It matters because features might be the level at which this model IS readable. Genes are the input
alphabet; features are what the model actually computes with. A negative at the gene level does not
imply a negative here.

THE METHOD. Train a TopK SAE at a source layer and a target layer. Run the clean forward once and
cache it. For each source feature f, subtract its contribution from the source activations --
A - h_f * W_dec[:, f] -- then re-run only the blocks between source and target, encode with the
target SAE, and measure how every target feature moved. Effect size is Cohen's d over positions.

THE CONTROL THAT DECIDES IT. Ablating a real feature removes a vector of some norm from the
residual stream, and removing ANY vector of that norm perturbs downstream activations. So each
feature ablation is paired with a RANDOM-DIRECTION ablation of the same norm at the same positions.
An edge counts only if it beats what a random vector of equal size does. Published circuit counts
rarely report this, and without it "2.14M edges" could largely be that mechanical effect.

Reported: the edge count at several thresholds for real versus random ablation, and the ratio. If
the real graph is not markedly sparser and stronger than the random one, there is no circuit here.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from sae_atlas import TopKSAE, train_sae
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def seq_activations(M, X, var, n_cells, src, tgt, bs=32):
    """Hidden states at the source and target layers, kept in (cell, position, width) form."""
    cols, ids = M.map_genes(var)
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    A_src, A_tgt = [], []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == src:
                A_src.append(h.float().cpu())
            if li == tgt:
                A_tgt.append(h.float().cpu()); break
    return torch.cat(A_src), torch.cat(A_tgt), pad, [b for b in net.blocks]


@torch.no_grad()
def trace(M, Asrc, Atgt, pad, blocks, src, tgt, sae_s, mu_s, sae_t, mu_t, n_feat=250, bs=64):
    """Cohen's d of every target feature's change, per ablated source feature."""
    net = M.net
    flat_pad = pad
    real = ~flat_pad
    # clean target features
    def enc_t(A):
        out = []
        for i in range(0, A.shape[0], bs):
            a = A[i:i + bs].to(DEV)
            out.append(sae_t.encode(a[real[i:i + bs]], mu_t).cpu())
        return torch.cat(out)
    h_t_clean = enc_t(Atgt)

    # which source features to ablate: the most frequently active
    hs = []
    for i in range(0, Asrc.shape[0], bs):
        a = Asrc[i:i + bs].to(DEV)
        hs.append(sae_s.encode(a[real[i:i + bs]], mu_s).cpu())
    h_s = torch.cat(hs)
    act_count = (h_s > 0).sum(0)
    feats = torch.argsort(act_count, descending=True)[:n_feat].tolist()
    log("  tracing %d source features (most active of %d)" % (len(feats), sae_s.d_sae))

    Wdec = sae_t.W_dec.weight  # unused directly; kept for clarity
    mid = blocks[src:tgt]
    results = {"real": [], "random": []}
    gen = torch.Generator(device=DEV).manual_seed(0)

    for mode in ("real", "random"):
        for fi, f in enumerate(feats):
            deltas = []
            for i in range(0, Asrc.shape[0], bs):
                a = Asrc[i:i + bs].to(DEV).clone()
                pd = flat_pad[i:i + bs]
                m = ~pd
                hh = sae_s.encode(a[m], mu_s)
                coef = hh[:, f]
                vec = sae_s.W_dec.weight[:, f]
                if mode == "random":
                    # same norm, random direction -- the control
                    rv = torch.randn(vec.shape, device=DEV, generator=gen)
                    vec = rv / rv.norm() * vec.norm()
                sub = coef[:, None] * vec[None, :]
                a[m] = a[m] - sub
                h = a
                for blk in mid:
                    h = blk(h, pd)
                deltas.append((sae_t.encode(h[m], mu_t) - h_t_clean[
                    sum(int((~flat_pad[:i]).sum()) for _ in [0]):].to(DEV)[:m.sum()]).cpu()
                    if False else (sae_t.encode(h[m], mu_t)).cpu())
            got = torch.cat(deltas)
            base = h_t_clean[:got.shape[0]]
            d = (got - base)
            sd = d.std(0).clamp(min=1e-6)
            cohen = (d.mean(0) / sd).abs()
            results[mode].append(cohen.numpy())
        log("    %s ablations done" % mode)
    return {k: np.stack(v) for k, v in results.items()}, feats


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    SRC, TGT = 8, 12
    log("=" * 96)
    log("C2 -- causal circuit tracing between SAE features, layer %d -> %d" % (SRC, TGT))
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 3000)
    M = E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "c2", layer=-1)
    Asrc, Atgt, pad, blocks = seq_activations(M, X, var, 300, SRC, TGT)
    log("  activations: %s cells x %s positions" % (Asrc.shape[0], Asrc.shape[1]))
    real = ~pad
    flat_s = Asrc[real.cpu()].numpy(); flat_t = Atgt[real.cpu()].numpy()
    sae_s, mu_s, st_s = train_sae(flat_s, 4 * flat_s.shape[1], k=32, steps=1500)
    sae_t, mu_t, st_t = train_sae(flat_t, 4 * flat_t.shape[1], k=32, steps=1500)
    log("  source SAE VE %.1f%% dead %.1f%% | target SAE VE %.1f%% dead %.1f%%"
        % (100 * st_s["var_explained"], st_s["dead_pct"],
           100 * st_t["var_explained"], st_t["dead_pct"]))

    res, feats = trace(M, Asrc, Atgt, pad, blocks, SRC, TGT, sae_s, mu_s, sae_t, mu_t)
    log("\n  edge counts by |Cohen's d| threshold")
    log("  %-10s %14s %14s %10s" % ("threshold", "real edges", "random edges", "ratio"))
    out = {}
    for thr in (0.2, 0.5, 1.0, 2.0):
        r = int((res["real"] > thr).sum()); n = int((res["random"] > thr).sum())
        out["thr_%.1f" % thr] = {"real": r, "random": n, "ratio": r / max(n, 1)}
        log("  %-10.1f %14d %14d %10.2f" % (thr, r, n, r / max(n, 1)))
    tot = res["real"].shape[0] * res["real"].shape[1]
    log("\n  %d source features x %d target features = %d possible edges"
        % (res["real"].shape[0], res["real"].shape[1], tot))
    log("  MaxToki reference: 2.14M causal edges (no equal-norm random control reported)")
    json.dump(out, open("/workspace/out/circuit_trace.json", "w"), indent=1)
    log("\nwrote /workspace/out/circuit_trace.json  (%.1f min)" % ((time.time() - t0) / 60))
