"""D0 -- does the weights-only read predict what the model actually does?

THIS IS THE GATE. The paper's claim is that our architecture lets you read the gene-gene
interaction off the weights with no forward pass. "Readable" has to mean something testable:
a quantity computed from weights alone must predict how the model responds when you change an
input. If it does not, the claim is dead and everything downstream changes shape.

We already know one version of this fails. The shipped bilinear-FFN cross-term probe scores
+0.015 and -0.021 against the model's own in-silico knockdown (BENCHMARK.md, 136 and 112 TFs),
with a perturbation-specific gain of -0.0006 -- feed it the wrong gene's ranking and nothing
changes. The reason is structural: BilinearFFN is position-wise, so a forward pass never
multiplies two different genes together. ATTENTION IS THE ONLY GENE-TO-GENE CHANNEL in this
architecture, so the read has to be built from QK/OV, not from the FFN.

THE WEIGHTS-ONLY READ. For layer l, head h, with no data at all:
    M_qk = Wq^T Wk / sqrt(d_head)        M_ov = Wo Wv
    x_g  = gene_emb[g] + val_emb(mean bin)      (the value slot fixed at its average)
    s_ij = x_i^T M_qk x_j                        a_ij = s_ij^2 / sum_j s_ij^2
    influence(j -> i) = sum over layers,heads of  a_ij * ||M_ov x_j||
This is first-order: it ignores how layers compose. That is deliberate -- it is the simplest
honest version, and if even this does not track the model, the elaborate versions will not either.

THE MEASURED EFFECT. Take real cells containing gene j. Replace j's expression bin with the mask
token (id 51 -- in distribution, the model was trained with masking) and record how the model's
predicted bin changes at every other gene. That is the model's own answer to "what does j do here".

THREE CONTROLS, all in this script, because each kills a different way of being wrong:
  wrong-gene permutation   score gene j's predicted profile against gene k's measured profile.
                           This is exactly what exposed the FFN probe. If the score does not
                           drop, the read carries no gene-specific information.
  random weights           same architecture, untrained. If an untrained model's read scores the
                           same, we are measuring parameter statistics, not learned biology.
  abundance                partial out the target's mean expression and detection rate. Abundance
                           drives both sides of this correlation and has faked results here before.

Bootstrap is over SOURCE GENES, never over pairs: a pair-level bootstrap once gave a random
ordering a "significant" 0.4536 [0.4452, 0.4620].
"""
import argparse, json, os, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def weights_only_influence(M, panel_ids, mean_bin):
    """The whole point: no forward pass, no data. Returns (n_panel, n_panel) influence[j->i]."""
    net = M.net
    E = net.gene_emb.weight[torch.as_tensor(panel_ids, device=DEV)]          # (P, d)
    vb = net.val_emb.weight[mean_bin]                                         # (d,)
    X = (E + vb[None, :]).float()                                             # (P, d)
    P = X.shape[0]
    infl = torch.zeros(P, P, device=DEV)
    for blk in net.blocks:
        at = blk.attn
        h, dh = at.h, at.dh
        q = at.Wq(X).view(P, h, dh).transpose(0, 1)          # (h, P, dh)
        k = at.Wk(X).view(P, h, dh).transpose(0, 1)
        v = at.Wv(X).view(P, h, dh).transpose(0, 1)
        s = (q @ k.transpose(-2, -1)) / np.sqrt(dh)          # (h, P, P)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        # how much each source writes, after the output projection
        ov = at.Wo.weight.view(at.d, h, dh).permute(1, 2, 0)  # (h, dh, d)
        wnorm = torch.linalg.vector_norm(v @ ov, dim=-1)      # (h, P)
        infl += (a * wnorm[:, None, :]).sum(0)                # broadcast over source j
    return infl.cpu().numpy()


@torch.no_grad()
def measured_effect(M, X, var, panel_sym, n_cells, bs=32, log=log):
    """Mask each panel gene's value in cells that contain it; record the change everywhere else."""
    cols, ids = M.map_genes(var)
    sym_of = {int(i): str(var[c]) for c, i in zip(cols, ids)}
    rng = np.random.default_rng(0)
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, rng)
    g, v, pad = M._pack(G, V, NN)
    base = M.net(g, v, pad).float()                                # (B, L) predicted bin

    want = {s: k for k, s in enumerate(panel_sym)}
    vid_of_sym = {sym_of[int(i)]: int(i) for i in ids if int(i) in sym_of}
    P = len(panel_sym)
    num = np.zeros((P, P), np.float64); den = np.zeros((P, P), np.float64)
    # position of every panel gene in every cell
    gid2panel = {vid_of_sym[s]: want[s] for s in panel_sym if s in vid_of_sym}
    Gc = G.copy()
    pos = [[] for _ in range(P)]
    tgt_idx = np.full(G.shape, -1, np.int64)
    for i in range(G.shape[0]):
        for jpos in range(int(NN[i])):
            p = gid2panel.get(int(Gc[i, jpos]))
            if p is not None:
                pos[p].append((i, jpos)); tgt_idx[i, jpos] = p

    for pi in range(P):
        occ = pos[pi]
        if len(occ) < 10:
            continue
        rows = np.array([o[0] for o in occ]); cjs = np.array([o[1] for o in occ])
        for a0 in range(0, len(rows), bs):
            r, c = rows[a0:a0 + bs], cjs[a0:a0 + bs]
            vv = v[r].clone()
            vv[torch.arange(len(r), device=DEV), torch.as_tensor(c, device=DEV)] = M.MASK_BIN
            pert = M.net(g[r], vv, pad[r]).float()
            d = (pert - base[r]).cpu().numpy()
            ti = tgt_idx[r]
            for row in range(len(r)):
                m = ti[row] >= 0
                if not m.any():
                    continue
                cols_t = ti[row][m]
                num[pi, cols_t] += d[row][m]; den[pi, cols_t] += 1
    eff = np.divide(num, np.maximum(den, 1), out=np.zeros_like(num), where=den > 0)
    return eff, den


def score(pred, meas, den, min_targets=30, seed=0):
    """Median Spearman across SOURCE genes, bootstrapped over source genes."""
    from scipy.stats import spearmanr
    rhos, srcs = [], []
    P = pred.shape[0]
    for j in range(P):
        m = (den[j] > 0) & (np.arange(P) != j)
        if m.sum() < min_targets:
            continue
        a, b = pred[j][m], meas[j][m]
        if np.std(a) < 1e-12 or np.std(b) < 1e-12:
            continue
        rhos.append(spearmanr(a, b).correlation); srcs.append(j)
    if not rhos:
        return None
    rhos = np.array(rhos)
    rng = np.random.default_rng(seed)
    bs = [np.median(rng.choice(rhos, len(rhos), replace=True)) for _ in range(2000)]
    return {"median_rho": float(np.median(rhos)), "mean_rho": float(np.mean(rhos)),
            "ci_lo": float(np.percentile(bs, 2.5)), "ci_hi": float(np.percentile(bs, 97.5)),
            "n_source_genes": int(len(rhos)),
            "frac_positive": float((rhos > 0).mean())}


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layer", type=int, default=10)
    ap.add_argument("--panel", type=int, default=200)
    ap.add_argument("--cells", type=int, default=200)
    ap.add_argument("--out", default="/workspace/out/d0_faithfulness.json")
    args = ap.parse_args()

    t0 = time.time()
    log("=" * 100)
    log("D0 -- does the weights-only read predict the model's own behaviour?")
    log("=" * 100)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)

    rep = {"panel": args.panel, "cells": args.cells}
    for tag, rand in (("trained", False), ("random_weights", True)):
        M = E.Scratch(args.ckpt, "d0_%s" % tag, layer=args.layer, random_init=rand)
        cols, ids = M.map_genes(var)
        # panel: the most frequently present genes, so masking has cells to act in
        Xs = sp.csr_matrix(X[:, cols])
        freq = np.asarray((Xs > 0).mean(0)).ravel()
        order = np.argsort(-freq)[:args.panel]
        panel_sym = [str(var[cols[o]]) for o in order]
        panel_ids = [int(ids[o]) for o in order]
        mean_bin = int(round(M.N_BINS / 2))

        pred = weights_only_influence(M, panel_ids, mean_bin)
        meas, den = measured_effect(M, X, var, panel_sym, args.cells)
        s = score(pred, meas, den)
        # wrong-gene permutation: the control that exposed the FFN probe
        rng = np.random.default_rng(0)
        perm = rng.permutation(len(panel_sym))
        s_perm = score(pred[perm], meas, den)
        rep[tag] = {"real": s, "permuted": s_perm}
        log("\n  %-16s median rho %+.4f  [%.4f, %.4f]  over %d source genes  (%.0f%% positive)"
            % (tag, s["median_rho"], s["ci_lo"], s["ci_hi"], s["n_source_genes"],
               100 * s["frac_positive"]))
        log("  %-16s WRONG-GENE control    %+.4f  [%.4f, %.4f]"
            % ("", s_perm["median_rho"], s_perm["ci_lo"], s_perm["ci_hi"]))
        if tag == "trained":
            # abundance: partial out the target's own expression and detection rate
            from scipy.stats import spearmanr
            t = np.asarray(Xs.sum(1)).ravel(); t[t == 0] = 1
            Z = sp.diags(1e4 / t) @ Xs; Z.data = np.log1p(Z.data)
            ab = np.asarray(Z.mean(0)).ravel()[order]
            dt = freq[order]
            r_ab_pred = spearmanr(pred.mean(0), ab).correlation
            r_ab_meas = spearmanr(np.abs(meas).mean(0), ab).correlation
            rep["abundance"] = {"pred_vs_abundance": float(r_ab_pred),
                                "measured_vs_abundance": float(r_ab_meas)}
            log("  %-16s target abundance drives: prediction rho %+.3f | measurement rho %+.3f"
                % ("", r_ab_pred, r_ab_meas))
        del M; torch.cuda.empty_cache()

    tr = rep["trained"]["real"]["median_rho"]; pm = rep["trained"]["permuted"]["median_rho"]
    rd = rep["random_weights"]["real"]["median_rho"]
    log("\n" + "=" * 100)
    log("  DECISION: trained %+.4f | wrong-gene %+.4f | random-weights %+.4f" % (tr, pm, rd))
    verdict = ("PASS -- run the full programme" if tr >= 0.30 else
               "WEAK -- proceed but quote rho in every weight-space sentence" if tr >= 0.15 else
               "FAIL -- the 'weights predict behaviour' claim is dead; pivot")
    log("  %s" % verdict)
    rep["verdict"] = verdict
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    json.dump(rep, open(args.out, "w"), indent=1)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
