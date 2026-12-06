"""The DIRECTED half of the bilinear cross-term — the one probe popularity cannot fake.

The shipped probe symmetrises:
    I(g,h) = 0.5 * W2[(W1a x_g)(*)(W1b x_h) + (W1a x_h)(*)(W1b x_g)]
and measured |S - S^T| / |S| = 0.0000 — literally no direction. Everything called a "regulatory edge"
in this project so far is a symmetric affinity.

Since W1a != W1b, the two halves differ. Keep only one:
    D(g->h) = || W2[(W1a x_g) (*) (W1b x_h)] ||_2
which is genuinely asymmetric: D(g->h) != D(h->g).

WHY THIS ESCAPES THE POPULARITY CONFOUND. The degree/popularity confound killed the symmetric probe:
a score with an identical row for every TF beat it. But the ORIENTATION test below compares D(g->h)
against D(h->g) — the SAME TWO GENES in both directions. Any per-gene property (popularity,
abundance, expression) contributes equally to both and cancels exactly. A symmetric score scores
exactly 0.5 by construction. So does popularity. Only a genuinely directed signal can beat chance.

Two tests:
  1. ORIENTATION — on DoRothEA TF->TF edges that are strictly one-way (g regulates h, h does not
     regulate g), is D(g->h) > D(h->g)? Chance is 0.5 and the symmetric probe is pinned there.
  2. EDGE DETECTION under the 3-D (popularity-controlled) null — does the directed score recover
     edges better than the symmetric one now that centrality is matched away?
"""
import os, sys, json, glob, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED, MATCH_WIN  # noqa: E402
from score_2d import auroc  # noqa: E402
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def match3(pf, nf, pos, neg):
    from scipy.spatial import cKDTree
    mu, sd = nf.mean(0), nf.std(0) + 1e-9
    tree = cKDTree((nf - mu) / sd); q = (pf - mu) / sd
    K = min(60, len(neg)); _, ii = tree.query(q, k=K)
    if K == 1:
        ii = ii[:, None]
    used, pairs = set(), []
    for pi in range(len(q)):
        for j in ii[pi]:
            if int(j) not in used:
                used.add(int(j)); pairs.append((pos[pi], neg[int(j)])); break
    return pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--reps", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--sym", required=True)
    ap.add_argument("--layer", type=int, default=9); ap.add_argument("--out", required=True)
    ap.add_argument("--device", default=None)
    args = ap.parse_args()
    dev = args.device or ("mps" if torch.backends.mps.is_available() else "cpu")

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]; tf2t = json.loads(str(d["tf2t"]))
    genes = list(dict.fromkeys(pool + tfs)); gi = {g: i for i, g in enumerate(genes)}
    z = np.load(args.reps)
    R = torch.from_numpy(z["gsum"][args.layer]).float()
    cnt = torch.from_numpy(z["gcnt"]).float().clamp(min=1).unsqueeze(1)
    R = (R / cnt); R = (R / (R.norm(dim=1, keepdim=True) + 1e-8)).to(dev)
    seen = torch.from_numpy(z["gcnt"]).to(dev) > 0

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    del ck
    f = m.blocks[args.layer].ffn
    W1a = f.linear1a.weight.detach().to(dev); W1b = f.linear1b.weight.detach().to(dev)
    W2 = f.linear2.weight.detach().to(dev)
    del m
    pid = torch.tensor([gi[g] for g in pool], device=dev)
    tid = torch.tensor([gi[t] for t in tfs], device=dev)

    # D[g,h] = || W2[(W1a x_g) (*) (W1b x_h)] ||  -- one half only, no symmetrisation
    Dm = np.zeros((T, P), np.float32)
    with torch.no_grad():
        Bh = R[pid] @ W1b.t()                       # (P, dff) : targets in slot b
        for t0 in range(0, T, 12):
            ag = R[tid[t0:t0 + 12]] @ W1a.t()       # (c, dff) : TFs in slot a
            inter = ag[:, None, :] * Bh[None]
            Dm[t0:t0 + 12] = (inter @ W2.t()).norm(dim=-1).float().cpu().numpy()
            del inter
    miss = (~seen[pid]).cpu().numpy(); Dm[:, miss] = 0.0
    S = np.nan_to_num(np.load(args.sym)["ffn"][args.layer]).astype(np.float64)

    ci = {g: j for j, g in enumerate(pool)}
    both = [t for t in tfs if t in ci]
    ti = {t: i for i, t in enumerate(tfs)}
    sub_d = np.array([[Dm[ti[a], ci[b]] for b in both] for a in both])
    sub_s = np.array([[S[ti[a], ci[b]] for b in both] for a in both])
    asym_d = np.abs(sub_d - sub_d.T).mean() / (np.abs(sub_d).mean() + 1e-12)
    asym_s = np.abs(sub_s - sub_s.T).mean() / (np.abs(sub_s).mean() + 1e-12)
    print(f"[as] asymmetry |X-X^T|/|X|:  directed {asym_d:.4f}   symmetric {asym_s:.4f}", flush=True)

    # ---------- TEST 1: orientation on strictly one-way DoRothEA TF->TF edges ----------
    tset = {t: set(tf2t.get(t, [])) for t in tfs}
    pairs = []
    for a in both:
        for b in both:
            if a == b:
                continue
            ab = ci[b] in tset[a]; ba = ci[a] in tset.get(b, set())
            if ab and not ba:
                pairs.append((a, b))
    print(f"[as] {len(pairs)} strictly one-way TF->TF DoRothEA edges", flush=True)
    res = {}
    for nm, X in (("directed  D(g->h)", Dm), ("symmetric (control)", S)):
        w = sum(1 for a, b in pairs if X[ti[a], ci[b]] > X[ti[b], ci[a]])
        tie = sum(1 for a, b in pairs if X[ti[a], ci[b]] == X[ti[b], ci[a]])
        acc = (w + 0.5 * tie) / len(pairs)
        rng = np.random.default_rng(SEED)
        v = np.array([1.0 if X[ti[a], ci[b]] > X[ti[b], ci[a]] else
                      (0.5 if X[ti[a], ci[b]] == X[ti[b], ci[a]] else 0.0) for a, b in pairs])
        bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(5000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        res[nm] = dict(acc=float(acc), lo=float(lo), hi=float(hi), ties=int(tie))
        print(f"     {nm:<22}{acc:.4f}  [{lo:.4f}, {hi:.4f}]  ties={tie}"
              f"{'  ** ABOVE CHANCE **' if lo > 0.5 else ''}", flush=True)

    # ---------- TEST 2: edge detection under the popularity-controlled null ----------
    valid = np.ones((T, P), bool)
    for fp in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        zz = np.load(fp)
        if "cnt" in zz:
            valid &= (zz["cnt"] >= 3)
    print(f"\n[as] edge detection, 3-D null (co-expression + abundance + popularity)")
    print(f"     {'probe':<22}{'2-D':>9}{'3-D':>9}")
    for nm, X in (("directed", Dm.astype(np.float64)), ("symmetric", S)):
        tot = X.sum(0)
        a2, a3 = [], []
        for r in range(T):
            cols = set(tf2t.get(tfs[r], []))
            pos = [j for j in cols if valid[r, j]]
            neg = [j for j in range(P) if j not in cols and valid[r, j]]
            if len(pos) < 3 or len(neg) < 3:
                continue
            dl = tot - X[r]
            pr2 = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
            if len(pr2) >= 3:
                a2.append(auroc(X[r, [a for a, _ in pr2]], X[r, [b for _, b in pr2]]))
            pf = np.stack([COEX[r, pos], ABUND[pos], dl[pos]], 1)
            nf = np.stack([COEX[r, neg], ABUND[neg], dl[neg]], 1)
            pr3 = match3(pf, nf, pos, neg)
            if len(pr3) >= 3:
                a3.append(auroc(X[r, [a for a, _ in pr3]], X[r, [b for _, b in pr3]]))
        res[nm + "_edge"] = dict(two_d=float(np.mean(a2)), three_d=float(np.mean(a3)), n=len(a3))
        print(f"     {nm:<22}{np.mean(a2):>9.4f}{np.mean(a3):>9.4f}   ({len(a3)} TFs)", flush=True)
    np.savez_compressed(args.out.replace(".json", "_matrix.npz"), directed=Dm)
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"\n[as] wrote {args.out}")


if __name__ == "__main__":
    main()
