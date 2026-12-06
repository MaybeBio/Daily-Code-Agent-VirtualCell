"""C1 -- is the weights-only failure about OUR architecture, or about weight reads in general?

D0/D1 found that a weights-only gene-gene read predicts our model's masking response at rho =
-0.035 -- the same as a wrong-gene permutation -- while the target itself is highly reproducible
(split-half 0.769) and a context-informed attention read does carry real signal (separation 0.12).

That negative is only interpretable next to a comparison. Two readings are possible and they lead
to very different papers:

  (a) weight-based reads fail for EVERY transformer, ours included. Then the paper's contribution
      is a well-controlled general negative, and the tensor architecture is beside the point.
  (b) weight-based reads work for a softmax/GELU model and fail for ours. That would be much worse
      for us -- it would mean the architecture we chose for interpretability is the harder one.
  (c) they fail for scGPT and work for ours. That is the paper we wanted, and D0 already rules it
      out.

So run the identical gate on scGPT: same cells, same 200-gene panel, same masking measurement, same
wrong-gene control, same bootstrap over source genes. The only differences are the ones the
architecture forces -- softmax instead of squared-score normalisation, and scGPT's own tokenizer.

scGPT's masking: its value slot is continuous, and its own pretraining masks expression with the
value -1 (args.json mask_value). That is used here rather than inventing a mask token.
"""
import json, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace"); sys.path.insert(0, "/workspace/gen1")
from d0_faithfulness import score
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def scgpt_weights_only(S, panel_ids):
    """Same construction as ours, with softmax in place of the squared-score normaliser."""
    import torch.nn.functional as F
    E = S.gene_emb.weight[torch.as_tensor(panel_ids, device=DEV)]
    X = S.enc_norm(E).float()
    P = X.shape[0]
    infl = torch.zeros(P, P, device=DEV)
    for blk in S.blocks:
        h, dh = blk.h, blk.dh
        qkv = blk.Wqkv(X).view(P, 3, h, dh).permute(1, 2, 0, 3)
        q, k, v = qkv
        s = (q @ k.transpose(-2, -1)) / np.sqrt(dh)
        a = F.softmax(s, dim=-1)
        ov = blk.out_proj.weight.view(-1, h, dh).permute(1, 2, 0)
        wn = torch.linalg.vector_norm(v @ ov, dim=-1)
        infl += (a * wn[:, None, :]).sum(0)
    return infl.cpu().numpy()


@torch.no_grad()
def scgpt_measured(S, X, var, panel_sym, n_cells, bs=16):
    cols, ids = S.map_genes(var)
    sym_of = {int(i): str(var[c]) for c, i in zip(cols, ids)}
    want = {s: k for k, s in enumerate(panel_sym)}
    gid2panel = {int(i): want[sym_of[int(i)]] for i in ids
                 if sym_of.get(int(i)) in want}
    rng = np.random.default_rng(0)
    G, V, Mk = S.tokenize(X[:n_cells], cols, ids, rng)
    g = torch.from_numpy(G).to(DEV); v = torch.from_numpy(V).to(DEV)
    m = torch.from_numpy(Mk).to(DEV)
    base = S.dec(S._fwd(g, v, m)).squeeze(-1).float()

    P = len(panel_sym)
    num = np.zeros((P, P)); den = np.zeros((P, P))
    tgt = np.full(G.shape, -1, np.int64)
    pos = [[] for _ in range(P)]
    for i in range(G.shape[0]):
        for t in range(G.shape[1]):
            if not Mk[i, t]:
                continue
            p = gid2panel.get(int(G[i, t]))
            if p is not None:
                tgt[i, t] = p; pos[p].append((i, t))
    for pi in range(P):
        occ = pos[pi]
        if len(occ) < 10:
            continue
        rows = np.array([o[0] for o in occ]); cjs = np.array([o[1] for o in occ])
        for a0 in range(0, len(rows), bs):
            r, c = rows[a0:a0 + bs], cjs[a0:a0 + bs]
            vv = v[r].clone()
            vv[torch.arange(len(r), device=DEV), torch.as_tensor(c, device=DEV)] = float(S.mask_value)
            pert = S.dec(S._fwd(g[r], vv, m[r])).squeeze(-1).float()
            d = (pert - base[r]).cpu().numpy()
            ti = tgt[r]
            for row in range(len(r)):
                mm = ti[row] >= 0
                if not mm.any():
                    continue
                num[pi, ti[row][mm]] += d[row][mm]; den[pi, ti[row][mm]] += 1
    eff = np.divide(num, np.maximum(den, 1), out=np.zeros_like(num), where=den > 0)
    return eff, den


if __name__ == "__main__":
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 96)
    log("C1 -- the identical faithfulness gate, run on scGPT (softmax + ReLU)")
    log("=" * 96)
    X, y, b, var = load("/workspace/data/immune.h5ad", 4000)
    S = E.ScGPT(layer=6)
    cols, ids = S.map_genes(var)
    Xs = sp.csr_matrix(X[:, cols])
    freq = np.asarray((Xs > 0).mean(0)).ravel()
    order = np.argsort(-freq)[:200]
    panel_sym = [str(var[cols[o]]) for o in order]
    panel_ids = [int(ids[o]) for o in order]

    pred = scgpt_weights_only(S, panel_ids)
    meas, den = scgpt_measured(S, X, var, panel_sym, 200)
    s = score(pred, meas, den)
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(panel_sym))
    sp_ = score(pred[perm], meas, den)

    # the same split-half ceiling, for scGPT
    idx = rng.permutation(X.shape[0])
    eA, dA = scgpt_measured(S, X[np.sort(idx[:400])], var, panel_sym, 400)
    eB, dB = scgpt_measured(S, X[np.sort(idx[400:800])], var, panel_sym, 400)
    from scipy.stats import spearmanr
    rel = []
    for j in range(len(panel_sym)):
        mm = (dA[j] > 0) & (dB[j] > 0) & (np.arange(len(panel_sym)) != j)
        if mm.sum() >= 30 and np.std(eA[j][mm]) > 1e-12 and np.std(eB[j][mm]) > 1e-12:
            rel.append(spearmanr(eA[j][mm], eB[j][mm]).correlation)
    ceil = float(np.median(rel)) if rel else float("nan")

    log("\n  scGPT weights-only read   median rho %+.4f  [%.4f, %.4f]  over %d source genes"
        % (s["median_rho"], s["ci_lo"], s["ci_hi"], s["n_source_genes"]))
    log("  wrong-gene control        median rho %+.4f  [%.4f, %.4f]"
        % (sp_["median_rho"], sp_["ci_lo"], sp_["ci_hi"]))
    log("  split-half ceiling        median rho %+.4f   (%d source genes)" % (ceil, len(rel)))
    log("\n  ours, for comparison:  read -0.0354 | wrong-gene -0.0310 | ceiling +0.7689")
    sep_s = abs(s["median_rho"] - sp_["median_rho"])
    log("\n  separation from the wrong-gene control:  scGPT %.4f   ours 0.0044" % sep_s)
    json.dump({"scgpt": {"real": s, "permuted": sp_, "ceiling": ceil},
               "ours_reference": {"real": -0.0354, "permuted": -0.0310, "ceiling": 0.7689}},
              open("/workspace/out/c1_scgpt_gate.json", "w"), indent=1)
    log("\nwrote /workspace/out/c1_scgpt_gate.json  (%.1f min)" % ((time.time() - t0) / 60))
