"""IDEA 1 — use the model as a SIMULATOR instead of reading its weights.

Every probe in this project so far reads STATIC WEIGHTS at ONE layer. This runs the network: knock a
TF's expression down to the lowest bin in cells where it is expressed, re-run the forward pass, and
measure how far each other gene's PREDICTED expression moves. The resulting TF x target matrix
integrates all 24 layers, attention, the FFN and the residual stream at once — and it is the in-silico
analogue of the Replogle CRISPRi test that the weight-read edges already pass.

    score(g, h) = | mean_cells [ yhat_h(g knocked down) - yhat_h(baseline) ] |

The signed mean is saved alongside, since its sign is the activation/repression direction.

COST CONTROL. One baseline forward over a FIXED cell panel, reused by every TF; then one ablated
forward per TF over the (capped) subset of that panel where the TF actually appears. A TF absent from
a cell's top-512 tokens cannot be knocked down in it, so those cells carry no information and are
skipped. This turns an O(TFs x cells) job into something that finishes in under an hour on MPS.

NOTE ON THE NULL. The knocked-down gene g is itself in the sequence, so yhat_g moves trivially; g is
excluded from its own row. Everything else is scored on the benchmark's own 2-D matched sets.
"""
import os, sys, json, glob, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc  # noqa: E402
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--panel", type=int, default=256, help="cells in the shared baseline panel")
    ap.add_argument("--per-tf", type=int, default=32, help="max ablated cells per TF")
    ap.add_argument("--batch", type=int, default=16)
    ap.add_argument("--device", default=None)
    args = ap.parse_args()
    dev = args.device or ("cuda" if torch.cuda.is_available() else "mps")

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    col = {g: j for j, g in enumerate(pool)}
    COEX, ABUND = d["coex"], d["abund"]; tf2t = json.loads(str(d["tf2t"]))

    # ---- benchmark validity + matched sets (the TFs we will actually score) ----
    valid = np.ones((T, P), bool)
    for f in sorted(glob.glob(os.path.join(args.mats, "*.npz"))):
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    sets = []
    for r in range(T):
        cols = set(tf2t.get(tfs[r], []))
        pos = [j for j in cols if valid[r, j]]
        neg = [j for j in range(P) if j not in cols and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    score_rows = sorted({r for r, _, _ in sets})
    print(f"[ko] {len(sets)} scorable TFs", flush=True)

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); del ck

    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    rng = np.random.default_rng(SEED)
    panel = np.sort(rng.choice(len(o_gid), min(args.panel, len(o_gid)), replace=False))
    gg = torch.from_numpy(o_gid[panel].astype(np.int64))
    vv = torch.from_numpy(o_val[panel]).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n[panel].astype(np.int64))
    pad = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(pad, torch.full_like(vv, N_BINS + 1), vv)
    Lseq = o_gid.shape[1]

    @torch.no_grad()
    def run(gid, vb, pd_):
        out = []
        for b0 in range(0, len(gid), args.batch):
            sl = slice(b0, min(b0 + args.batch, len(gid)))
            out.append(m(gid[sl].to(dev), vb[sl].to(dev), pd_[sl].to(dev)).float().cpu())
        return torch.cat(out)

    print(f"[ko] baseline forward over {len(panel)} panel cells", flush=True)
    Yb = run(gg, vv, pad).numpy()                                   # (panel, L)

    # position -> pool column, per panel cell (computed once)
    vid2col = {scv[g]: col[g] for g in pool if g in scv}
    pcol = np.full((len(panel), Lseq), -1, np.int32)
    for i in range(len(panel)):
        for pcs in range(int(nn_[i])):
            j = vid2col.get(int(gg[i, pcs]), -1)
            if j >= 0:
                pcol[i, pcs] = j
    # cells in which each TF appears
    tf_vid = {r: scv[tfs[r]] for r in score_rows if tfs[r] in scv}
    where = {r: np.array([i for i in range(len(panel))
                          if v in set(gg[i, :int(nn_[i])].tolist())]) for r, v in tf_vid.items()}

    DSUM = np.zeros((T, P), np.float64); DCNT = np.zeros((T, P), np.float64)
    done = 0
    for r in score_rows:
        cells = where.get(r, np.array([], int))
        if len(cells) == 0:
            continue
        if len(cells) > args.per_tf:
            cells = np.sort(rng.choice(cells, args.per_tf, replace=False))
        vid = tf_vid[r]
        vb = vv[cells].clone()
        gsel = gg[cells]
        hit = (gsel == vid)
        vb[hit] = 0                                                 # knock down to the lowest bin
        Ya = run(gsel, vb, pad[cells]).numpy()
        dl = Ya - Yb[cells]                                         # (k, L)
        pc = pcol[cells]
        ok = (pc >= 0) & (~hit.numpy())                             # exclude g's own position
        np.add.at(DSUM[r], pc[ok], dl[ok])
        np.add.at(DCNT[r], pc[ok], 1.0)
        done += 1
        if done % 20 == 0:
            print(f"    {done}/{len(score_rows)} TFs", flush=True)

    D = DSUM / np.maximum(DCNT, 1.0)
    D[DCNT < 3] = 0.0                                               # too few cells to trust
    S = np.abs(D)
    cov = float((DCNT >= 3)[np.array(score_rows)].mean())
    print(f"[ko] coverage: {cov*100:.1f}% of (TF,target) cells have >=3 observations", flush=True)

    aus = [auroc(S[r, pp], S[r, nn]) for r, pp, nn in sets if DCNT[r].max() >= 3]
    a = float(np.mean(aus))
    bs = np.array([np.mean(np.array(aus)[rng.integers(0, len(aus), len(aus))]) for _ in range(5000)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    # signed variant: does the direction of the response carry extra signal?
    aus_signed = [auroc(-D[r, pp], -D[r, nn]) for r, pp, nn in sets if DCNT[r].max() >= 3]
    print(f"\nin-silico knockdown |Δŷ| : AUROC {a:.4f}  [{lo:.4f}, {hi:.4f}]  n={len(aus)} TFs")
    print(f"signed (−Δŷ, i.e. 'knockdown lowers h'): {np.mean(aus_signed):.4f}")
    print(f"reference — weight-read FFN probe on the same sets: 0.6508")
    np.savez_compressed(args.out, delta=D.astype(np.float32), count=DCNT.astype(np.float32),
                        auroc=a, lo=lo, hi=hi, n_tf=len(aus))
    json.dump(dict(auroc=a, lo=float(lo), hi=float(hi), n_tf=len(aus),
                   auroc_signed=float(np.mean(aus_signed)), coverage=cov,
                   panel=int(len(panel)), per_tf=args.per_tf),
              open(args.out.replace(".npz", ".json"), "w"), indent=1)
    print(f"[ko] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
