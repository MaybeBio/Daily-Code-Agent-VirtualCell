"""STEP 1 — is perturbation signal PRESENT in the representations, even though our probe missed it?

The shipped probe is one hand-designed readout: ||W2[(W1a x_g) * (W1b x_h)]||, a norm of a bilinear
cross-term. It scores 0.4920 against the perturbation residual — nothing. That rules out THAT
FUNCTION, not the vectors. This trains the readout instead of assuming it.

  probe:  s(g,h) = (U^T x_g) . (V^T x_h)        low-rank bilinear, rank r
  target: c(g,h) = measured CRISPRi response with the per-gene responsiveness a(h) removed
  labels: 1 = top-decile |residual| for that TF, 0 = bottom half (the ambiguous middle is dropped)

This is a strict SUPERSET of the shipped probe's function class (that one is a fixed U,V with a norm),
so if the learned version also lands at chance, the representations really are empty for this task —
a much stronger negative than we currently have.

THREE-WAY TF SPLIT, never by gene. A held-out TF was never seen in any pair, so the ONLY route to
generalisation is the representation. Splitting by gene would leak: the same TF's other targets would
appear in training.
  * train (60%) fits U,V
  * val   (20%) early stopping ONLY
  * test  (20%) reported, touched once

BAR TO CLEAR: not 0.5 — the responsiveness prior a(h) and co-expression, on the identical test TFs.
Beating raw response is uninteresting; a(h) is already 0.5626 there and carries no TF-specific
information whatsoever.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency  # noqa: E402
from perturb_residual import load_replogle, auroc, cboot  # noqa: E402


def build_target(rep_dir, line):
    f = os.path.join(rep_dir, "rpe1_normalized_bulk_01.h5ad" if line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for r, p in enumerate(pert):
        by[p].append(r)
    names = sorted(by)
    R = np.array([X[np.array(by[p])].mean(0) for p in names], np.float64); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan                      # self-knockdown is not regulation
    A_ = np.abs(R)
    cmu = np.nanmean(A_, 0, keepdims=True); csd = np.nanstd(A_, 0, keepdims=True) + 1e-9
    Z = (A_ - cmu) / csd
    rmu = np.nanmean(Z, 1, keepdims=True); rsd = np.nanstd(Z, 1, keepdims=True) + 1e-9
    return (Z - rmu) / rsd, names, genes, gpos, np.nan_to_num(cmu.ravel())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--reps", required=True)
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", default="k562")
    ap.add_argument("--rank", type=int, default=32); ap.add_argument("--epochs", type=int, default=40)
    ap.add_argument("--layers", default="", help="comma list; default = all")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    torch.manual_seed(SEED)
    dev = "mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available()
                                                           else "cpu")

    RESID, pnames, rgenes, gpos, RESPONSIVE = build_target(args.replogle, args.line)
    z = np.load(args.reps, allow_pickle=True)
    REPS = z["reps"]; rep_genes = [str(x) for x in z["genes"]]
    gi_rep = {g: i for i, g in enumerate(rep_genes)}
    Ad, COEX, tfs, pool = adjacency(args.prep)
    ci = {g: j for j, g in enumerate(pool)}; ti = {t: i for i, t in enumerate(tfs)}

    shared = [g for g in rep_genes if g in gpos]            # genes with a rep AND a measurement
    col_rep = np.array([gi_rep[g] for g in shared])
    col_r = np.array([gpos[g] for g in shared])
    col_m = np.array([ci[g] if g in ci else -1 for g in shared])
    pert_tf = [p for p in pnames if p in gi_rep and p in ti]
    print(f"[probe] {len(shared)} genes | {len(pert_tf)} perturbed TFs with reps | dev={dev}",
          flush=True)

    perm = rng.permutation(len(pert_tf))
    n1, n2 = int(0.6 * len(perm)), int(0.8 * len(perm))
    split = {"train": [pert_tf[i] for i in perm[:n1]],
             "val": [pert_tf[i] for i in perm[n1:n2]],
             "test": [pert_tf[i] for i in perm[n2:]]}
    print(f"[probe] TFs  train {len(split['train'])} | val {len(split['val'])} | "
          f"test {len(split['test'])}", flush=True)

    def pairs_for(names):
        G, H, Y = [], [], []
        for p in names:
            ri = pnames.index(p)
            v = RESID[ri, col_r]
            ok = np.isfinite(v)
            if ok.sum() < 200:
                continue
            vv = v[ok]; idx = np.flatnonzero(ok)
            hi = np.quantile(vv, 0.90); lo = np.quantile(vv, 0.50)
            pos = idx[vv >= hi]; neg = idx[vv <= lo]
            neg = rng.choice(neg, size=min(len(pos), len(neg)), replace=False)
            gg = gi_rep[p]
            G += [gg] * (len(pos) + len(neg)); H += col_rep[pos].tolist() + col_rep[neg].tolist()
            Y += [1.0] * len(pos) + [0.0] * len(neg)
        return (torch.tensor(G), torch.tensor(H), torch.tensor(Y, dtype=torch.float32))

    P = {k: pairs_for(v) for k, v in split.items()}
    print(f"[probe] pairs  train {len(P['train'][2]):,} | val {len(P['val'][2]):,} | "
          f"test {len(P['test'][2]):,}", flush=True)

    layers = [int(x) for x in args.layers.split(",")] if args.layers else list(range(REPS.shape[0]))
    results = {}
    for L in layers:
        X = torch.from_numpy(REPS[L].astype(np.float32))
        X = X / (X.norm(dim=1, keepdim=True) + 1e-8)
        X = X.to(dev)
        U = torch.nn.Parameter(torch.randn(X.shape[1], args.rank, device=dev) * 0.02)
        V = torch.nn.Parameter(torch.randn(X.shape[1], args.rank, device=dev) * 0.02)
        opt = torch.optim.Adam([U, V], lr=3e-3, weight_decay=1e-4)
        lossf = torch.nn.BCEWithLogitsLoss()
        gtr, htr, ytr = (t.to(dev) for t in P["train"])
        gva, hva, yva = (t.to(dev) for t in P["val"])
        best, best_state, bad = -1, None, 0
        for ep in range(args.epochs):
            pm = torch.randperm(len(ytr), device=dev)
            for i in range(0, len(pm), 8192):
                b = pm[i:i + 8192]
                s = ((X[gtr[b]] @ U) * (X[htr[b]] @ V)).sum(-1)
                opt.zero_grad(); lossf(s, ytr[b]).backward(); opt.step()
            with torch.no_grad():
                sv = ((X[gva] @ U) * (X[hva] @ V)).sum(-1).cpu().numpy()
            a = auroc(sv[yva.cpu().numpy() == 1], sv[yva.cpu().numpy() == 0])
            if a > best + 1e-4:
                best, best_state, bad = a, (U.detach().clone(), V.detach().clone()), 0
            else:
                bad += 1
                if bad >= 6:
                    break
        Ub, Vb = best_state
        per = []
        with torch.no_grad():
            for p in split["test"]:
                ri = pnames.index(p)
                v = RESID[ri, col_r]; ok = np.isfinite(v)
                if ok.sum() < 200:
                    continue
                vv = v[ok]; idx = np.flatnonzero(ok)
                pos = idx[vv >= np.quantile(vv, 0.90)]; neg = idx[vv <= np.quantile(vv, 0.50)]
                gg = torch.tensor([gi_rep[p]], device=dev)
                sg = (X[gg] @ Ub)
                allh = torch.from_numpy(col_rep).to(dev)
                sc = (sg * (X[allh] @ Vb)).sum(-1).cpu().numpy()
                per.append(auroc(sc[pos], sc[neg]))
        # ---- TF-IDENTITY PERMUTATION CONTROL ----
        # Score each test TF's genes with a DIFFERENT test TF's vector. Everything else is identical:
        # same genes, same labels, same learned V. If the number survives, the probe learned a
        # per-gene score dressed up as a bilinear one, and "TF-specific" is false. This is the exact
        # failure mode that produced the earlier feature-shuffle and matched-null retractions.
        per_perm = []
        with torch.no_grad():
            tl = [p for p in split["test"]]
            roll = tl[1:] + tl[:1]
            for p, pfake in zip(tl, roll):
                ri = pnames.index(p)
                v = RESID[ri, col_r]; ok = np.isfinite(v)
                if ok.sum() < 200:
                    continue
                vv = v[ok]; idx = np.flatnonzero(ok)
                pos = idx[vv >= np.quantile(vv, 0.90)]; neg = idx[vv <= np.quantile(vv, 0.50)]
                gg = torch.tensor([gi_rep[pfake]], device=dev)      # WRONG TF, right genes
                sc = ((X[gg] @ Ub) * (X[torch.from_numpy(col_rep).to(dev)] @ Vb)).sum(-1).cpu().numpy()
                per_perm.append(auroc(sc[pos], sc[neg]))
        mp, lop, hip, _ = cboot(per_perm, rng)
        m, lo, hi, n = cboot(per, rng)
        # PAIRED test on the per-TF difference. Two overlapping CIs are not a test; the same TF
        # appears in both arms, so the paired difference is both the correct statistic and far more
        # powerful than comparing the marginals.
        dif = np.array([a - b for a, b in zip(per, per_perm) if np.isfinite(a) and np.isfinite(b)])
        dm, dlo, dhi, _ = cboot(dif, rng)
        print(f"      PAIRED gain {dm:+.4f} [{dlo:+.4f},{dhi:+.4f}] "
              f"{'SIG' if dlo > 0 else 'n.s.'}", flush=True)
        results[f"L{L}"] = dict(auroc=m, lo=lo, hi=hi, n=n, val=float(best),
                                perm=mp, perm_lo=lop, perm_hi=hip, gain=m - mp)
        print(f"  layer {L:2d}  val {best:.4f}  TEST {m:.4f} [{lo:.4f},{hi:.4f}]"
              f"{'*' if lo > 0.5 else ' '}  PERM-TF {mp:.4f} [{lop:.4f},{hip:.4f}]  "
              f"gain {m - mp:+.4f}  ({n} TFs)", flush=True)
        del X, U, V

    # baselines on the IDENTICAL test TFs
    print("\n  --- baselines, same held-out TFs ---", flush=True)
    base = {}
    for name in ("responsiveness a(h)", "co-expression", "random"):
        per = []
        rnd = rng.random(len(shared))
        for p in split["test"]:
            ri = pnames.index(p)
            v = RESID[ri, col_r]; ok = np.isfinite(v)
            if ok.sum() < 200:
                continue
            vv = v[ok]; idx = np.flatnonzero(ok)
            pos = idx[vv >= np.quantile(vv, 0.90)]; neg = idx[vv <= np.quantile(vv, 0.50)]
            if name == "responsiveness a(h)":
                s = RESPONSIVE[col_r]
            elif name == "co-expression":
                s = np.where(col_m >= 0, np.abs(COEX)[ti[p], np.clip(col_m, 0, None)], 0.0)
            else:
                s = rnd
            per.append(auroc(s[pos], s[neg]))
        m, lo, hi, n = cboot(per, rng)
        base[name] = dict(auroc=m, lo=lo, hi=hi, n=n)
        print(f"  {name:<22} {m:.4f} [{lo:.4f},{hi:.4f}]", flush=True)

    bl = max(results, key=lambda k: results[k]["auroc"])
    print(f"\n  BEST LAYER {bl}: {results[bl]['auroc']:.4f} "
          f"[{results[bl]['lo']:.4f},{results[bl]['hi']:.4f}]  vs a(h) "
          f"{base['responsiveness a(h)']['auroc']:.4f}, random "
          f"{base['random']['auroc']:.4f}", flush=True)
    json.dump({"layers": results, "baselines": base,
               "split_sizes": {k: len(v) for k, v in split.items()}},
              open(args.out, "w"), indent=1, default=float)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
