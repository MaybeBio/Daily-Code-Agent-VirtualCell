"""Save per-gene CONTEXTUAL REPRESENTATIONS per layer — the input a learned probe needs.

Everything scored so far has been a hand-designed READOUT of these vectors: the bilinear cross-term
norm ||W2[(W1a x_g) * (W1b x_h)]||. That probe scores 0.4920 against the perturbation residual, i.e.
nothing. But "one arbitrary function of the representations carries no signal" does NOT imply "the
representations carry no signal" — and those are different claims with different consequences. To
separate them we need the vectors themselves.

Identical forward path and identical accumulation to ffn_gpu.py (same cells, same tokenization, same
mean-over-occurrences), so a probe trained on these is reading exactly what the shipped probe read.

  python dump_reps.py --prep cd34_prep.npz --ckpt ...314M.pt --vocab vocab.json --out reps.npz
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--fp16", action="store_true", help="store as float16 (halves a ~900MB file)")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available()
                                                    else "cpu")
    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]

    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); del ck
    NL, dm = c["layers"], c["d"]

    genes = list(dict.fromkeys(pool + tfs))          # same ordering convention as ffn_gpu.py
    vid2sub = np.full(V, -1, np.int64)
    for i, g in enumerate(genes):
        if g in scv:
            vid2sub[scv[g]] = i
    nG = len(genes)
    print(f"[reps] d={dm} L={NL} | {nG} genes | {o_gid.shape[0]} cells | {dev}", flush=True)
    sub_map = torch.from_numpy(vid2sub).to(dev)
    RSUM = [torch.zeros(nG, dm, device=dev) for _ in range(NL)]
    RCNT = torch.zeros(nG, device=dev)

    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)

    with torch.no_grad():
        for b0 in range(0, gg.shape[0], args.batch):
            sl = slice(b0, min(b0 + args.batch, gg.shape[0]))
            gid = gg[sl].to(dev); vb = vv[sl].to(dev); pad = padm[sl].to(dev)
            x = m.gene_emb(gid) + m.val_emb(vb)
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
                sf = sub_map[gid.reshape(-1)]; keep = (~pad.reshape(-1)) & (sf >= 0)
                RSUM[Li].index_add_(0, sf[keep], x1.reshape(-1, dm)[keep])
                x = blk.norm2(x1 + blk.ffn(x1))
            sf = sub_map[gid.reshape(-1)]; keep = (~pad.reshape(-1)) & (sf >= 0)
            RCNT.index_add_(0, sf[keep], torch.ones(int(keep.sum()), device=dev))
            if b0 % 400 == 0:
                print(f"  {b0}/{gg.shape[0]}", flush=True)

    den = RCNT.clamp(min=1).unsqueeze(1)
    R = np.stack([(RSUM[L] / den).float().cpu().numpy() for L in range(NL)])
    R = R.astype(np.float16 if args.fp16 else np.float32)
    np.savez_compressed(args.out, reps=R, genes=np.array(genes),
                        seen=(RCNT > 0).cpu().numpy())
    print(f"[reps] wrote {args.out}  {R.shape}", flush=True)


if __name__ == "__main__":
    main()
