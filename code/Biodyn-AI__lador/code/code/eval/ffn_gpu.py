"""Bilinear FFN-interaction matrices on GPU, for the expanded (654 TF x 11,741 target) ground truth.

Locally this is ~1.5 PFLOP and takes 8+ hours; the naive loop recomputes Xp @ W1a and Xp @ W1b for
EVERY TF. Two changes make it minutes on a 4090:

  1. Hoist the per-target projections out of the TF loop. A = Xp@W1a^T and B = Xp@W1b^T depend only on
     the targets, so compute them ONCE per layer (not once per TF) — that alone is a ~650x saving on
     those two matmuls.
  2. Batch the TFs. The interaction for TF g against every target h is
        0.5 * (a_g ⊙ B + A ⊙ b_g) @ W2^T          -> row norms
     which broadcasts cleanly over a chunk of TFs at once.

Reps come from the same forward pass the attention probe uses, so the FFN matrices correspond to the
identical cells and tokenization.
"""
import os, sys, json, math, argparse
import numpy as np, torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=8); ap.add_argument("--tf-chunk", type=int, default=16)
    ap.add_argument("--device", default=None)
    ap.add_argument("--asym", action="store_true",
                    help="keep ONE half of the cross-term: D(g->h)=||W2[(W1a x_g)*(W1b x_h)]||, a "
                         "DIRECTED score. The shipped probe symmetrises and has |S-S^T|=0 exactly.")
    ap.add_argument("--only-layer", type=int, default=-1,
                    help="compute just this layer (the forward still runs in full)")
    ap.add_argument("--values", default="on", choices=["on", "off", "static"],
                    help="'off' drops the value embedding from the forward (expression-free reps); "
                         "'static' skips the forward entirely and uses x_g = gene_emb(g). Mirrors "
                         "gpl_ffn.py so our models get the same variants GPL was given.")
    args = ap.parse_args()
    dev = args.device or ("cuda" if torch.cuda.is_available() else "mps")
    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    T, P = len(tfs), len(pool)
    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval()
    NL, dm = c["layers"], c["d"]
    print(f"[ffn] d={dm} L={NL} | pool {P} x {T} TFs | {o_gid.shape[0]} cells", flush=True)

    # ---- accumulate per-gene contextual reps (same forward path as the attention probe) ----
    # Only the ~12k pool+TF genes are ever scored, so accumulate only those. Over the full 60,697-token
    # vocab the 24-layer table is 6 GB on the accelerator, which thrashes this box on long runs.
    genes = list(dict.fromkeys(pool + tfs))
    vid2sub = np.full(V, -1, np.int64)
    for _i, _g in enumerate(genes):
        if _g in scv:
            vid2sub[scv[_g]] = _i
    nG = len(genes)
    sub_map = torch.from_numpy(vid2sub).to(dev)
    RSUM = [torch.zeros(nG, dm, device=dev) for _ in range(NL)]
    RCNT = torch.zeros(nG, device=dev)
    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)
    if args.values == "static":
        # no forward at all: every layer's rep table is the raw gene embedding (the layer-0 limit)
        with torch.no_grad():
            E = m.gene_emb(torch.tensor([scv[g] if g in scv else 0 for g in genes], device=dev))
            for Li in range(NL):
                RSUM[Li] = E.clone()
            RCNT = torch.ones(nG, device=dev)
    else:
      with torch.no_grad():
        for b0 in range(0, gg.shape[0], args.batch):
            sl = slice(b0, min(b0 + args.batch, gg.shape[0]))
            gid = gg[sl].to(dev); vb = vv[sl].to(dev); pad = padm[sl].to(dev)
            x = m.gene_emb(gid) + (m.val_emb(vb) if args.values == "on" else 0)
            for Li, blk in enumerate(m.blocks):
                att = blk.attn
                B, Ln, _ = x.shape
                q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
                s = s.masked_fill(pad[:, None, None, :], 0.0)
                a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
                out = att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d))
                x1 = blk.norm1(x + out)
                sflat = sub_map[gid.reshape(-1)]; keep = (~pad.reshape(-1)) & (sflat >= 0)
                RSUM[Li].index_add_(0, sflat[keep], x1.reshape(-1, dm)[keep])
                x = blk.norm2(x1 + blk.ffn(x1))
            sflat = sub_map[gid.reshape(-1)]; keep = (~pad.reshape(-1)) & (sflat >= 0)
            RCNT.index_add_(0, sflat[keep], torch.ones(int(keep.sum()), device=dev))
            if b0 % 400 == 0:
                print(f"  reps {b0}/{gg.shape[0]}", flush=True)

    _gi = {g: i for i, g in enumerate(genes)}
    pid = torch.tensor([_gi[g] for g in pool], device=dev)
    tid = torch.tensor([_gi[t] for t in tfs], device=dev)
    seen = RCNT > 0
    MATS = np.zeros((NL, T, P), np.float32)
    with torch.no_grad():
        for Li in range(NL):
            if args.only_layer >= 0 and Li != args.only_layer:
                continue
            R = RSUM[Li] / RCNT.clamp(min=1).unsqueeze(1)
            R = R / (R.norm(dim=1, keepdim=True) + 1e-8)
            f = m.blocks[Li].ffn
            W1a, W1b, W2 = f.linear1a.weight, f.linear1b.weight, f.linear2.weight
            Xp = R[pid]                                   # (P, d)
            A = Xp @ W1a.t(); B = Xp @ W1b.t()            # HOISTED: once per layer, not per TF
            for t0 in range(0, T, args.tf_chunk):
                ti = tid[t0:t0 + args.tf_chunk]
                Xg = R[ti]                                # (c, d)
                ag = Xg @ W1a.t(); bg = Xg @ W1b.t()      # (c, dff)
                inter = (ag[:, None, :] * B[None]) if args.asym else \
                    0.5 * (ag[:, None, :] * B[None] + A[None] * bg[:, None, :])   # (c,P,dff)
                MATS[Li, t0:t0 + args.tf_chunk] = (inter @ W2.t()).norm(dim=-1).float().cpu().numpy()
                del inter
            # genes never observed have no rep -> leave 0 (scored as missing, same as local path)
            miss = ~seen[pid]
            MATS[Li][:, miss.cpu().numpy()] = 0.0
            print(f"  layer {Li+1}/{NL} done", flush=True)
    np.savez_compressed(args.out, ffn=MATS)
    print(f"[ffn] wrote {args.out}  shape {MATS.shape}", flush=True)


if __name__ == "__main__":
    main()
