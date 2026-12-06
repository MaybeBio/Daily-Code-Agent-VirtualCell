"""The bilinear-FFN interaction probe for GPL models — with expression ON and OFF.

GPL blocks contain the SAME `BilinearFFN` (linear1a/linear1b/linear2) as our models, so the FFN
cross-term probe applies unchanged:

    I(g,h) = 0.5 * W2[ (W1a x_g) (*) (W1b x_h) + (W1a x_h) (*) (W1b x_g) ]      score = ||I||_2

It has never been computed correctly for a GPL model. The numbers in the ENETS2 breadth scan came
through `cross_model_attention`'s hand-rolled block, which drops RoPE — and since GPLTensor has no
value embedding, that means those reps saw no expression at all.

Three variants, matching the attention experiment:
  --values on   reps from the true forward (RoPE-on-rank + causal mask)
  --values off  reps from the expression-free forward (no RoPE, no causal) — the variant that beat
                everything on GPL attention
  --values static  no forward at all: x_g = gene_emb(g). The layer-0 limit, cells never used; the
                cross-term is then a pure function of the embedding table and one layer's FFN weights.

Reps are the post-attention residual x1 = norm1(x + attn(x)), the same point in the block that
ffn_gpu.py uses for our models, and are accumulated only over the pool+TF genes.
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "gpl_tensor"))
from gpl_model import GPLTensor, build_rope, apply_rope  # noqa: E402
from unified_grn import SEED  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--values", default="off", choices=["on", "off", "static"])
    ap.add_argument("--untrained", action="store_true")
    ap.add_argument("--batch", type=int, default=8); ap.add_argument("--tf-chunk", type=int, default=16)
    ap.add_argument("--device", default=None)
    args = ap.parse_args()
    dev = args.device or ("cuda" if torch.cuda.is_available() else "mps")
    rope = causal = (args.values == "on")

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    genes = list(dict.fromkeys(pool + tfs)); gi = {g: i for i, g in enumerate(genes)}; nG = len(genes)
    vid2sub = np.full(V, -1, np.int64)
    for g in genes:
        if g in scv:
            vid2sub[scv[g]] = gi[g]
    sub_p = torch.tensor([gi[g] for g in pool], device=dev)
    sub_t = torch.tensor([gi[g] for g in tfs], device=dev)

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    torch.manual_seed(SEED)
    m = GPLTensor(V, c["d"], c["layers"], c["heads"], c["dff"])
    if not args.untrained:
        m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); NL, dm = c["layers"], c["d"]; del ck
    print(f"[gf] {os.path.basename(args.ckpt)} values={args.values} untrained={args.untrained}",
          flush=True)

    GSUM = [torch.zeros(nG, dm, device=dev) for _ in range(NL)]
    GCNT = torch.zeros(nG, device=dev)
    if args.values == "static":
        # no forward: every layer's rep table is the raw embedding
        E = m.gene_emb.weight.detach()
        idx = torch.tensor([scv[g] if g in scv else 0 for g in genes], device=dev)
        for Li in range(NL):
            GSUM[Li] = E[idx].clone()
        GCNT = torch.ones(nG, device=dev)
    else:
        o_gid, o_n = d["ours_gid"], d["ours_n"]
        N, L = o_gid.shape
        rng = np.random.default_rng(SEED)
        sub_map = torch.from_numpy(vid2sub).to(dev)
        with torch.no_grad():
            for b0 in range(0, N, args.batch):
                sl = slice(b0, min(b0 + args.batch, N))
                gb = o_gid[sl]; nb = o_n[sl]
                gid = np.zeros((len(gb), L), np.int64); rk = np.zeros((len(gb), L), np.int64)
                pd = np.ones((len(gb), L), bool)
                for i in range(len(gb)):
                    n = int(nb[i]); pm = rng.permutation(n)
                    gid[i, :n] = gb[i, :n][pm]; rk[i, :n] = pm; pd[i, :n] = False
                gid_t = torch.from_numpy(gid).to(dev); pad = torch.from_numpy(pd).to(dev)
                cos, sin = build_rope(m.d // m.nh, torch.from_numpy(rk).to(dev))
                x = m.gene_emb(gid_t)
                B, Ln, _ = x.shape
                caus = torch.triu(torch.ones(Ln, Ln, device=dev, dtype=torch.bool), diagonal=1)
                sub = sub_map[gid_t]; keep = (~pad) & (sub >= 0); flat = sub[keep]
                for Li, blk in enumerate(m.blocks):
                    att = blk.attn
                    q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                    k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                    v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                    if rope:
                        q = apply_rope(q, cos, sin); k = apply_rope(k, cos, sin)
                    s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
                    bm = pad[:, None, None, :].clone()
                    if causal:
                        bm = bm | caus[None, None]
                    s = s.masked_fill(bm, 0.0)
                    a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
                    x1 = blk.norm1(x + att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d)))
                    GSUM[Li].index_add_(0, flat, x1[keep])
                    x = blk.norm2(x1 + blk.ffn(x1))
                GCNT.index_add_(0, flat, torch.ones(len(flat), device=dev))
                if b0 % 400 == 0:
                    print(f"    reps {b0}/{N}", flush=True)

    seen = GCNT > 0
    MATS = np.zeros((NL, T, P), np.float32)
    with torch.no_grad():
        for Li in range(NL):
            R = GSUM[Li] / GCNT.clamp(min=1).unsqueeze(1)
            R = R / (R.norm(dim=1, keepdim=True) + 1e-8)
            f = m.blocks[Li].ffn
            W1a, W1b, W2 = f.linear1a.weight, f.linear1b.weight, f.linear2.weight
            Xp = R[sub_p]; A_ = Xp @ W1a.t(); B_ = Xp @ W1b.t()
            for t0 in range(0, T, args.tf_chunk):
                ti = sub_t[t0:t0 + args.tf_chunk]; Xg = R[ti]
                ag = Xg @ W1a.t(); bg = Xg @ W1b.t()
                inter = 0.5 * (ag[:, None, :] * B_[None] + A_[None] * bg[:, None, :])
                MATS[Li, t0:t0 + args.tf_chunk] = (inter @ W2.t()).norm(dim=-1).float().cpu().numpy()
                del inter
            MATS[Li][:, (~seen[sub_p]).cpu().numpy()] = 0.0
            print(f"    layer {Li+1}/{NL}", flush=True)
    np.savez_compressed(args.out, ffn=MATS)
    print(f"[gf] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
