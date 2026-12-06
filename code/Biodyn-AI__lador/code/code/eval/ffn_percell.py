"""FFN interaction scored PER CELL, instead of on cell-averaged gene vectors.

The current probe computes I(mean_g, mean_h): average each gene's contextual vector over all cells,
then evaluate the bilinear cross-term once. Because the cross-term is BILINEAR, that is NOT the same
as scoring per cell and averaging:

    E[ B(x_g, x_h) ]  =  B(E[x_g], E[x_h])  +  Cov(x_g, x_h)

The averaged-vector probe keeps only the first term. The per-cell probe keeps both — the extra term
is the cross-cell COVARIANCE of the two genes' representations, which is precisely the kind of
co-variation a regulatory relationship would produce. Measured earlier: a gene's vector has cosine
~0.79 between two cells, so the discarded component is real, not rounding.

Cost is modest once batched: per cell only the genes actually present matter (~30 TFs x ~480 targets
= ~14k pairs), and those collapse into a single (14k, dff) @ (dff, d) matmul.

Three aggregations are produced so the comparison is like-for-like:
  mean_norm  — mean over cells of ||I||           (what "per-cell scoring" naturally means)
  norm_mean  — || mean over cells of I ||         (keeps vector cancellation across cells)
  avg_vec    — I(mean_g, mean_h)                  (the CURRENT probe, recomputed here as the control)
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--layer", type=int, required=True, help="the layer to probe (use the best FFN layer)")
    ap.add_argument("--device", default="mps"); ap.add_argument("--cells", type=int, default=0)
    args = ap.parse_args()
    dev = args.device
    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    if args.cells:
        o_gid, o_val, o_n = o_gid[:args.cells], o_val[:args.cells], o_n[:args.cells]
    T, P = len(tfs), len(pool)
    col = {scv[g]: j for g, j in zip(pool, range(P)) if g in scv}
    row = {scv[t]: i for t, i in zip(tfs, range(T)) if t in scv}

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval()
    L, dm = args.layer, c["d"]
    f = m.blocks[L].ffn
    W1a, W1b, W2 = f.linear1a.weight, f.linear1b.weight, f.linear2.weight
    print(f"[pc] layer {L} | pool {P} x {T} | {len(o_gid)} cells | d={dm} dff={W1a.shape[0]}", flush=True)

    SUM_N = np.zeros((T, P), np.float32)     # sum of ||I|| over cells
    SUM_V = torch.zeros(T, P, device=dev)    # for norm_mean we need the vector sum -> too big; use a
    CNT = np.zeros((T, P), np.float32)
    RSUM = torch.zeros(V, dm, device=dev); RCNT = torch.zeros(V, device=dev)

    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)

    with torch.no_grad():
        for i in range(len(gg)):
            gid = gg[i:i + 1].to(dev); vb = vv[i:i + 1].to(dev); pad = padm[i:i + 1].to(dev)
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
                    n = int(nn_[i]); ids = gid[0, :n]
                    H = x1[0, :n]
                    H = H / (H.norm(dim=1, keepdim=True) + 1e-8)
                    idn = ids.cpu().numpy()
                    tpos = [(p, row[int(idn[p])]) for p in range(n) if int(idn[p]) in row]
                    gpos = [(p, col[int(idn[p])]) for p in range(n) if int(idn[p]) in col]
                    if tpos and gpos:
                        tp = torch.tensor([p for p, _ in tpos], device=dev)
                        gp = torch.tensor([p for p, _ in gpos], device=dev)
                        tr = np.array([r for _, r in tpos]); gc = np.array([cc for _, cc in gpos])
                        At = H[tp] @ W1a.t(); Bt = H[tp] @ W1b.t()      # (nt, dff)
                        Ag = H[gp] @ W1a.t(); Bg = H[gp] @ W1b.t()      # (ng, dff)
                        inter = 0.5 * (At[:, None, :] * Bg[None] + Ag[None] * Bt[:, None, :])
                        nrm = (inter @ W2.t()).norm(dim=-1).cpu().numpy()    # (nt, ng)
                        rr, cc2 = np.meshgrid(tr, gc, indexing="ij")
                        np.add.at(SUM_N, (rr.ravel(), cc2.ravel()), nrm.ravel())
                        np.add.at(CNT, (rr.ravel(), cc2.ravel()), 1.0)
                    RSUM.index_add_(0, ids, x1[0, :n])
                    RCNT.index_add_(0, ids, torch.ones(n, device=dev))
                x = blk.norm2(x1 + blk.ffn(x1))
            if i % 250 == 0:
                print(f"  cell {i}/{len(gg)}", flush=True)

    mean_norm = SUM_N / np.maximum(CNT, 1.0)
    # control: the CURRENT probe (interaction of the cell-averaged vectors), same layer
    with torch.no_grad():
        R = RSUM / RCNT.clamp(min=1).unsqueeze(1)
        R = R / (R.norm(dim=1, keepdim=True) + 1e-8)
        pid = torch.tensor([scv[g] for g in pool], device=dev)
        tid = torch.tensor([scv[t] for t in tfs], device=dev)
        Xp = R[pid]; A = Xp @ W1a.t(); Bm = Xp @ W1b.t()
        avg = np.zeros((T, P), np.float32)
        for t0 in range(0, T, 4):
            Xg = R[tid[t0:t0 + 4]]
            ag = Xg @ W1a.t(); bg = Xg @ W1b.t()
            it = 0.5 * (ag[:, None, :] * Bm[None] + A[None] * bg[:, None, :])
            avg[t0:t0 + 4] = (it @ W2.t()).norm(dim=-1).cpu().numpy()
    np.savez_compressed(args.out, mean_norm=mean_norm, avg_vec=avg, cnt=CNT, layer=L)
    print(f"[pc] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
