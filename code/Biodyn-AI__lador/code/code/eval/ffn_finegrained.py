"""Finer-grained readouts of the bilinear FFN interaction than ‖symmetrised cross-term‖.

The shipped probe computes  ‖ W2[ ½((W1a x_g)⊙(W1b x_h) + (W1a x_h)⊙(W1b x_g)) ] ‖.
It discards two things on purpose, and both are testable:

  ASYMMETRY. The two products are NOT equal — g through branch a vs g through branch b are different
  computations. Symmetrising averages that away. Regulation is directed, so the asymmetry is exactly
  the part that could carry direction.
      fwd(g,h) = ‖W2[(W1a x_g)⊙(W1b x_h)]‖
      rev(g,h) = ‖W2[(W1a x_h)⊙(W1b x_g)]‖

  OUTPUT DIRECTION. Taking a norm collapses a d-dim vector to a scalar. In a masked-value model the
  FFN output is written into the residual stream, which is ultimately read out as expression. So a
  more mechanistic question is whether the g–h interaction writes TOWARD gene h:
      proj(g→h) = ⟨ W2[(W1a x_g)⊙(W1b x_h)] , e_h ⟩      (e_h = h's gene embedding, unit-norm)
  This is directed by construction and needs no symmetrisation.

Scored against the same matched sets as everything else, so the comparison is like-for-like.
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--layer", type=int, required=True)
    ap.add_argument("--device", default="mps"); ap.add_argument("--tf-chunk", type=int, default=4)
    args = ap.parse_args()
    dev = args.device
    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    T, P = len(tfs), len(pool)
    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval()
    L, dm = args.layer, c["d"]

    # ---- contextual reps at layer L (same as the shipped probe) ----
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
            if b0 % 800 == 0:
                print(f"  reps {b0}/{len(gg)}", flush=True)

    f = m.blocks[L].ffn
    W1a, W1b, W2 = f.linear1a.weight, f.linear1b.weight, f.linear2.weight
    with torch.no_grad():
        R = RSUM / RCNT.clamp(min=1).unsqueeze(1)
        R = R / (R.norm(dim=1, keepdim=True) + 1e-8)
        pid = torch.tensor([scv[g] for g in pool], device=dev)
        tid = torch.tensor([scv[t] for t in tfs], device=dev)
        Xp = R[pid]
        A = Xp @ W1a.t(); Bm = Xp @ W1b.t()
        E = m.gene_emb.weight[pid]                       # target gene embeddings
        E = E / (E.norm(dim=1, keepdim=True) + 1e-8)
        SYM = np.zeros((T, P), np.float32); FWD = np.zeros((T, P), np.float32)
        REV = np.zeros((T, P), np.float32); PRJ = np.zeros((T, P), np.float32)
        for t0 in range(0, T, args.tf_chunk):
            Xg = R[tid[t0:t0 + args.tf_chunk]]
            ag = Xg @ W1a.t(); bg = Xg @ W1b.t()
            f_ = ag[:, None, :] * Bm[None]               # (c,P,dff)  g->a, h->b
            r_ = A[None] * bg[:, None, :]                # (c,P,dff)  h->a, g->b
            Of = f_ @ W2.t(); Or = r_ @ W2.t()           # (c,P,d)
            SYM[t0:t0 + args.tf_chunk] = (0.5 * (Of + Or)).norm(dim=-1).cpu().numpy()
            FWD[t0:t0 + args.tf_chunk] = Of.norm(dim=-1).cpu().numpy()
            REV[t0:t0 + args.tf_chunk] = Or.norm(dim=-1).cpu().numpy()
            PRJ[t0:t0 + args.tf_chunk] = (Of * E[None]).sum(-1).cpu().numpy()
            del f_, r_, Of, Or
        print(f"  layer {L} done", flush=True)
    np.savez_compressed(args.out, sym=SYM, fwd=FWD, rev=REV, proj=PRJ,
                        asym=FWD - REV, layer=L)
    print(f"[fg] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
