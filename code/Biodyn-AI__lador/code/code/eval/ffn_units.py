"""Per-hidden-unit analysis of the bilinear FFN: where does the regulatory signal live?

The shipped probe collapses all dff hidden units into ‖W2·c(g,h)‖. Each unit is a multiplicative
feature detector in its own right:

    c_k(g,h) = (W1a x_g)_k·(W1b x_h)_k + (W1a x_h)_k·(W1b x_g)_k

so the FFN hands us interpretable interaction features WITHOUT training an SAE — no reconstruction
loss, no dead features. This asks whether the signal is concentrated in a few units (interpretable,
and a potentially better probe) or smeared across all of them (the current probe is already optimal).

CIRCULARITY IS THE WHOLE DIFFICULTY. With 2,048 units and ~9k matched pairs, selecting units on the
labels and scoring on the same TFs is guaranteed to look excellent and mean nothing. So unit
selection is done LEAVE-ONE-TF-OUT: rank units on the other TFs, evaluate on the held-out TF. The
in-sample number is reported ALONGSIDE, purely to show how large the overfitting gap is.

Only the matched pairs are needed (~9k), so the per-unit matrix is (n_pairs, dff) — small.
"""
import os, sys, json, math, glob, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import auroc  # noqa: E402
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--layer", type=int, required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--device", default="mps")
    args = ap.parse_args()
    dev = args.device
    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = {tfs.index(k): v for k, v in json.loads(str(d["tf2t"])).items() if k in tfs}
    COEX, ABUND = d["coex"], d["abund"]
    T, P = len(tfs), len(pool)
    va = np.ones((T, P), bool)
    for f in glob.glob(os.path.join(args.mats, "*.npz")):
        va &= (np.load(f)["cnt"] >= 3)
    sets = []
    for r in range(T):
        cols = set(tf2t.get(r, []))
        pos = [j for j in cols if va[r, j]]
        neg = [j for j in range(P) if j not in cols and va[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    print(f"[u] {len(sets)} TFs, {sum(len(p)*2 for _,p,_ in sets)} matched pairs", flush=True)

    # ---- contextual reps at the probe layer ----
    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval()
    L, dm = args.layer, c["d"]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    RSUM = torch.zeros(V, dm, device=dev); RCNT = torch.zeros(V, device=dev)
    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)
    with torch.no_grad():
        for b0 in range(0, len(gg), 8):
            sl = slice(b0, min(b0 + 8, len(gg)))
            gid = gg[sl].to(dev); vb = vv[sl].to(dev); pad = padm[sl].to(dev)
            x = m.gene_emb(gid) + m.val_emb(vb)
            for Li, blk in enumerate(m.blocks):
                att = blk.attn; B, Ln, _ = x.shape
                q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
                s = s.masked_fill(pad[:, None, None, :], 0.0)
                a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
                out = att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d))
                x1 = blk.norm1(x + out)
                if Li == L:
                    flat = gid.reshape(-1); keep = ~pad.reshape(-1)
                    RSUM.index_add_(0, flat[keep], x1.reshape(-1, dm)[keep])
                    RCNT.index_add_(0, flat[keep], torch.ones(int(keep.sum()), device=dev))
                x = blk.norm2(x1 + blk.ffn(x1))
    f = m.blocks[L].ffn
    W1a, W1b = f.linear1a.weight, f.linear1b.weight
    with torch.no_grad():
        R = RSUM / RCNT.clamp(min=1).unsqueeze(1)
        R = R / (R.norm(dim=1, keepdim=True) + 1e-8)
        # per-unit cross-term for the matched pairs ONLY -> (n_pairs, dff)
        rows, labs, tfid = [], [], []
        for ti, (r, pp, nn) in enumerate(sets):
            gvec = R[torch.tensor([scv[tfs[r]]], device=dev)]
            ag = gvec @ W1a.t(); bg = gvec @ W1b.t()
            for arr, lab in ((pp, 1), (nn, 0)):
                hv = R[torch.tensor([scv[pool[j]] for j in arr], device=dev)]
                ah = hv @ W1a.t(); bh = hv @ W1b.t()
                cc = (ag * bh + ah * bg)                       # (n, dff)
                rows.append(cc.cpu().numpy()); labs += [lab]*len(arr); tfid += [ti]*len(arr)
        Cmat = np.concatenate(rows, 0); y = np.array(labs); tfi = np.array(tfid)
    dff = Cmat.shape[1]
    print(f"[u] per-unit matrix {Cmat.shape}", flush=True)

    # ONE pass: per-TF x per-unit AUROC table. The naive version recomputed this inside every
    # leave-one-out fold -> 213 full passes over a 36k x 2048 matrix. With the table, a fold is a
    # mean over rows, so LOTO costs nothing.
    valid_tf = [ti for ti in range(len(sets))
                if (y[tfi == ti].sum() >= 2 and (1 - y[tfi == ti]).sum() >= 2)]
    AU = np.zeros((len(valid_tf), dff), np.float32)
    for row_i, ti in enumerate(valid_tf):
        sel = tfi == ti; yy = y[sel]; X = Cmat[sel]
        pos = X[yy == 1]; neg = X[yy == 0]
        gt = (pos[:, None, :] > neg[None, :, :]).sum((0, 1))
        eq = (pos[:, None, :] == neg[None, :, :]).sum((0, 1))
        AU[row_i] = (gt + 0.5 * eq) / (len(pos) * len(neg))
        if row_i % 50 == 0:
            print(f"    per-unit AUROC {row_i}/{len(valid_tf)}", flush=True)
    au = AU.mean(0)
    dev_ = np.abs(au - 0.5)
    print(f"\n[u] per-unit AUROC: max {au.max():.4f} min {au.min():.4f} mean|dev| {dev_.mean():.4f}")
    for th in (0.05, 0.10, 0.15):
        print(f"    units with |AUROC-0.5| > {th:.2f}: {(dev_ > th).sum()}/{dff} "
              f"({100*(dev_>th).mean():.1f}%)")

    K = 32
    def score_with(units, sgn, ti):
        sel = tfi == ti; yy = y[sel]
        s = (Cmat[sel][:, units] * sgn).sum(1)
        return auroc(s[yy == 1], s[yy == 0])
    top = np.argsort(-dev_)[:K]; sg = np.sign(au[top] - 0.5)
    ins = float(np.mean([score_with(top, sg, ti) for ti in valid_tf]))
    tot = AU.sum(0); n = len(valid_tf)
    loto = []
    for row_i, ti in enumerate(valid_tf):
        a_tr = (tot - AU[row_i]) / (n - 1)          # held-out fold, no recomputation
        dv = np.abs(a_tr - 0.5)
        tk = np.argsort(-dv)[:K]; s2 = np.sign(a_tr[tk] - 0.5)
        loto.append(score_with(tk, s2, ti))
    print(f"\n[u] top-{K} unit subset:")
    print(f"    IN-SAMPLE  (circular)      {ins:.4f}")
    print(f"    LEAVE-ONE-TF-OUT (honest)  {np.mean(loto):.4f}   <- compare to full-FFN probe 0.6508")
    np.savez_compressed(args.out, per_unit_auroc=au, layer=L, loto=np.array(loto), in_sample=ins)
    print(f"[u] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
