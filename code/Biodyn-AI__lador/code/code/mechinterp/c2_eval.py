"""
C2 evaluation -- the 2x2 decision experiment.

Four arms, 52M each, same 1M cells, same steps, same shared held-out split:
    arm1 softmax + GELU (the ordinary transformer baseline)
    arm2 softmax + bilinear
    arm3 sqnorm  + GELU
    arm4 sqnorm  + bilinear  (ours)

METRICS
 1. Capability parity -- held-out masked-value correlation on ONE shared set of cells, with the
    SAME mask pattern for every arm. Not optional: if the arms differ in capability, any
    interpretability difference is confounded.
 2. Faithfulness -- does the weights-only read predict the model's own behaviour? Median Spearman
    per source gene, bootstrapped over SOURCE GENES (never over pairs), with a wrong-gene
    permutation control.
 3. Interaction operator effective rank and top-2 mass (bilinear arms only -- see the note in the
    code, this asymmetry is the point rather than a gap).

CRITICAL FAIRNESS POINT. The weights-only read must use EACH ARM'S OWN normaliser. The shipped D0
read hardcodes a = s^2 / sum s^2. Scoring a softmax arm with the sqnorm read would hand the
comparison to our architecture by construction, and the falsifier below would be meaningless.

PRE-REGISTERED FALSIFIER (from PLAN.md):
    if arm1 (softmax + GELU) faithfulness lies INSIDE the bootstrap interval of arm4 (ours),
    "more interpretable" comes out of the title and the abstract.
"""
import argparse, glob, json, os, sys, time
import numpy as np
import torch
from scipy.stats import spearmanr

sys.path.insert(0, "/workspace/c2")
from scale_lib_c2 import ScratchSCGPT, N_BINS  # noqa: E402

DEV = "cuda"
SPLIT_SEED = 20260713          # must match the trainer's fixed split seed


def log(*a):
    print(*a, flush=True)


def load_arm(path):
    d = torch.load(path, map_location="cpu", weights_only=False)
    cfg = d["config"]
    m = ScratchSCGPT(cfg["V"] if "V" in cfg else d["model"]["gene_emb.weight"].shape[0],
                     d["kind"], cfg["d"], cfg["layers"], cfg["heads"], cfg["dff"], N_BINS,
                     cfg.get("attn", "sqnorm"))
    m.load_state_dict(d["model"])
    return m.to(DEV).eval(), cfg, d


def val_split(cache, n_val=2000):
    N = cache["gid"].shape[0]
    perm = torch.randperm(N, generator=torch.Generator().manual_seed(SPLIT_SEED))
    return perm[:min(n_val, N // 10)]


@torch.no_grad()
def capability(m, gid, val, mask, pad, bs=32):
    """Masked-value correlation on the shared held-out cells, with the shared mask."""
    MASK_BIN = N_BINS
    preds, tgts = [], []
    for i in range(0, gid.shape[0], bs):
        g = gid[i:i + bs].to(DEV); v = val[i:i + bs].to(DEV).clone()
        mm = mask[i:i + bs].to(DEV); pd = pad[i:i + bs].to(DEV)
        tgt = val[i:i + bs].to(DEV)[mm].float()
        v[mm] = MASK_BIN
        h = m.encode(g, v, pd)
        preds.append(m.dec(h)[mm].squeeze(-1).float().cpu()); tgts.append(tgt.cpu())
    p = torch.cat(preds).numpy(); t = torch.cat(tgts).numpy()
    return float(np.corrcoef(p, t)[0, 1])


@torch.no_grad()
def weights_only_influence(m, panel, mean_bin):
    """No forward pass, no data. Uses THIS ARM'S normaliser -- softmax or sqnorm.

    influence(j -> i) = sum over layers, heads of  a_ij * ||M_ov x_j||
    """
    n = len(panel)
    ids = torch.tensor(panel, device=DEV)
    x = m.gene_emb(ids) + m.val_emb(torch.full((n,), int(mean_bin), device=DEV))   # (n, d)
    x = x.double()
    total = torch.zeros(n, n, device=DEV, dtype=torch.float64)
    for blk in m.blocks:
        at = blk.attn
        is_soft = at.__class__.__name__ == "SoftmaxAttn"
        dh, h = at.dh, at.h
        Wq, Wk = at.Wq.weight.double(), at.Wk.weight.double()
        Wv, Wo = at.Wv.weight.double(), at.Wo.weight.double()
        for hh in range(h):
            sl = slice(hh * dh, (hh + 1) * dh)
            Mqk = (Wq[sl, :].T @ Wk[sl, :]) / np.sqrt(dh)
            Mov = Wo[:, sl] @ Wv[sl, :]
            s = x @ Mqk @ x.T                                   # (n, n) scores
            if is_soft:
                a = torch.softmax(s, dim=-1)
            else:
                a = s * s
                a = a / (a.sum(-1, keepdim=True) + 1e-6)
            mag = (x @ Mov.T).norm(dim=-1)                      # ||M_ov x_j||
            total += a * mag[None, :]
    return total.T.cpu().numpy()          # influence[j -> i]


@torch.no_grad()
def measured_effect(m, gid, val, pad, panel, n_cells=200, bs=16):
    """Mask each panel gene in cells that contain it; record the change at every other panel gene."""
    MASK_BIN = N_BINS
    pos = {g: k for k, g in enumerate(panel)}
    n = len(panel)
    acc = np.zeros((n, n)); cnt = np.zeros((n, n))
    g_ = gid[:n_cells].to(DEV); v_ = val[:n_cells].to(DEV); p_ = pad[:n_cells].to(DEV)
    base = []
    for i in range(0, g_.shape[0], bs):
        base.append(m.dec(m.encode(g_[i:i + bs], v_[i:i + bs], p_[i:i + bs])).squeeze(-1).cpu())
    base = torch.cat(base)
    for k, gene in enumerate(panel):
        hit = (g_ == gene) & (~p_)
        rows = hit.any(1).nonzero().flatten()
        if rows.numel() < 5:
            continue
        gg = g_[rows]; vv = v_[rows].clone(); pp = p_[rows]
        vv[hit[rows]] = MASK_BIN
        out = []
        for i in range(0, gg.shape[0], bs):
            out.append(m.dec(m.encode(gg[i:i + bs], vv[i:i + bs], pp[i:i + bs])).squeeze(-1).cpu())
        out = torch.cat(out)
        d = (out - base[rows.cpu()]).numpy()
        gr = gg.cpu().numpy(); pr = pp.cpu().numpy()
        for r in range(gr.shape[0]):
            for c in range(gr.shape[1]):
                if pr[r, c]:
                    continue
                t = pos.get(int(gr[r, c]))
                if t is None or t == k:
                    continue
                acc[k, t] += d[r, c]; cnt[k, t] += 1
    return acc / np.maximum(cnt, 1), cnt


def score(pred, meas, cnt, min_targets=30, seed=0, n_boot=2000):
    """Median Spearman across SOURCE genes, bootstrapped over source genes."""
    rhos = []
    for j in range(pred.shape[0]):
        ok = (cnt[j] >= 5)
        ok[j] = False
        if ok.sum() < min_targets:
            continue
        r = spearmanr(pred[j][ok], meas[j][ok]).statistic
        if np.isfinite(r):
            rhos.append(r)
    if len(rhos) < 10:
        return None
    rhos = np.array(rhos)
    rng = np.random.default_rng(seed)
    bs = [np.median(rng.choice(rhos, len(rhos), replace=True)) for _ in range(n_boot)]
    return {"median_rho": float(np.median(rhos)), "ci_lo": float(np.percentile(bs, 2.5)),
            "ci_hi": float(np.percentile(bs, 97.5)), "n_source_genes": int(len(rhos)),
            "pct_positive": float((rhos > 0).mean() * 100)}


@torch.no_grad()
def interaction_spectrum(m):
    """Gram closed form G = W2[(A A^T)*(B B^T)]W2^T -- bilinear arms only.

    A GELU FFN has no input-INDEPENDENT second-order operator: its curvature depends on where you
    evaluate it. That asymmetry is the architecture's actual selling point, so it is reported as a
    property, not scored as a gap.
    """
    out = []
    for li, blk in enumerate(m.blocks):
        f = blk.ffn
        if not hasattr(f, "linear1a"):
            return None
        A = f.linear1a.weight.double(); B = f.linear1b.weight.double(); W2 = f.linear2.weight.double()
        G = W2 @ ((A @ A.T) * (B @ B.T)) @ W2.T
        ev = torch.linalg.eigvalsh(0.5 * (G + G.T)).clamp(min=0)
        ev = ev.flip(0)
        p = ev / ev.sum().clamp(min=1e-30)
        p = p[p > 0]
        out.append({"layer": li, "eff_rank": float(torch.exp(-(p * p.log()).sum())),
                    "top2_mass": float(ev[:2].sum() / ev.sum().clamp(min=1e-30)),
                    "dim": int(G.shape[0])})
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt-dir", default="/workspace/c2/ckpt")
    ap.add_argument("--cache", default="/workspace/c2/cache_1M.pt")
    ap.add_argument("--panel", type=int, default=150)
    ap.add_argument("--cells", type=int, default=200)
    ap.add_argument("--out", default="/workspace/out/c2_eval.json")
    args = ap.parse_args()
    t0 = time.time()

    log("=" * 100)
    log("C2 -- the 2x2 decision experiment")
    log("=" * 100)
    cache = torch.load(args.cache, weights_only=False)
    vidx = val_split(cache)
    gid = cache["gid"][vidx].long()
    raw = cache["val"][vidx]
    ncnt = cache["n"][vidx]
    # Padding is defined by the per-cell token count, NOT by the value: padded positions carry
    # PAD_VALUE = -2, which would index an embedding negatively. This is exactly what batch_of in
    # scale_lib does, and guessing it instead of copying it crashed the first run.
    L = gid.shape[1]
    pad = torch.arange(L)[None, :] >= ncnt[:, None]
    val = raw.clamp(0, N_BINS - 1).long()
    val = torch.where(pad, torch.full_like(val, N_BINS + 1), val)
    log("  shared held-out cells: %d, positions %d, real tokens %d"
        % (gid.shape[0], L, int((~pad).sum())))

    rng = torch.Generator().manual_seed(12345)
    mask = (torch.rand(val.shape, generator=rng) < 0.4) & (~pad)
    log("  shared mask: %d masked positions, identical for every arm" % int(mask.sum()))

    flat = gid[~pad].numpy()
    uniq, cts = np.unique(flat, return_counts=True)
    panel = [int(g) for g in uniq[np.argsort(-cts)][:args.panel]]
    mean_bin = float(val[~pad].float().mean())
    log("  panel: %d most frequent genes; mean expression bin %.2f" % (len(panel), mean_bin))

    rep = {}
    for path in sorted(glob.glob(os.path.join(args.ckpt_dir, "*.pt"))):
        name = os.path.basename(path)
        m, cfg, d = load_arm(path)
        arm = "%s+%s" % (cfg.get("attn", "?"), d["kind"])
        cap = capability(m, gid, val, mask, pad)
        pred = weights_only_influence(m, panel, round(mean_bin))
        meas, cnt = measured_effect(m, gid, val, pad, panel, n_cells=args.cells)
        s_real = score(pred, meas, cnt)
        perm = np.random.default_rng(0).permutation(len(panel))
        s_perm = score(pred[perm], meas, cnt)
        spec = interaction_spectrum(m)
        rep[arm] = {"file": name, "best_val_corr_train": d.get("best_val_corr"),
                    "best_step": d.get("best_step"), "capability": cap,
                    "faithfulness": s_real, "faithfulness_wronggene": s_perm,
                    "interaction": spec}
        log("\n  %-18s capability %.4f   faithfulness %s"
            % (arm, cap, ("%+.4f [%.4f, %.4f]" % (s_real["median_rho"], s_real["ci_lo"],
                                                  s_real["ci_hi"])) if s_real else "n/a"))
        del m
        torch.cuda.empty_cache()

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)

    # ---- the report -------------------------------------------------------------------
    log("\n" + "=" * 100)
    log("  %-20s %12s %22s %22s" % ("arm", "capability", "faithfulness", "wrong-gene control"))
    for arm in ("softmax+gelu", "softmax+bilinear", "sqnorm+gelu", "sqnorm+bilinear"):
        r = rep.get(arm)
        if not r:
            continue
        f = r["faithfulness"]; p = r["faithfulness_wronggene"]
        log("  %-20s %12.4f %22s %22s"
            % (arm, r["capability"],
               "%+.4f [%+.4f,%+.4f]" % (f["median_rho"], f["ci_lo"], f["ci_hi"]) if f else "n/a",
               "%+.4f" % p["median_rho"] if p else "n/a"))

    caps = [r["capability"] for r in rep.values()]
    log("\n  CAPABILITY PARITY GATE: spread %.4f across arms (max %.4f, min %.4f)"
        % (max(caps) - min(caps), max(caps), min(caps)))
    log("    If this spread is large the arms are not comparable and nothing below counts.")

    a1 = rep.get("softmax+gelu"); a4 = rep.get("sqnorm+bilinear")
    if a1 and a4 and a1["faithfulness"] and a4["faithfulness"]:
        f1, f4 = a1["faithfulness"], a4["faithfulness"]
        inside = f4["ci_lo"] <= f1["median_rho"] <= f4["ci_hi"]
        log("\n  PRE-REGISTERED FALSIFIER")
        log("    arm1 softmax+GELU faithfulness : %+.4f" % f1["median_rho"])
        log("    arm4 sqnorm+bilinear interval  : [%+.4f, %+.4f]" % (f4["ci_lo"], f4["ci_hi"]))
        log("    arm1 inside arm4's interval    : %s" % ("YES" if inside else "NO"))
        if inside:
            log("    => FALSIFIER FIRES. 'More interpretable' comes out of the title and abstract.")
        else:
            better = f4["median_rho"] > f1["median_rho"]
            log("    => falsifier does not fire; ours is %s than the ordinary transformer."
                % ("BETTER" if better else "WORSE"))
            if not better:
                log("    NOTE: outside the interval on the WRONG side is not a win. The ordinary")
                log("          transformer is more faithful, which is a stronger negative result.")
        rep["falsifier"] = {"arm1_median_rho": f1["median_rho"], "arm4_ci": [f4["ci_lo"], f4["ci_hi"]],
                            "fires": bool(inside)}
        with open(args.out, "w") as fh:
            json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
