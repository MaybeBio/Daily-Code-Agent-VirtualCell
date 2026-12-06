"""CIRCUIT edges: the OV-weighted direct path, through the only channel that can carry gene->gene
influence in this architecture.

WHY. `BilinearFFN.forward(x) = linear2(linear1a(x)*linear1b(x))` is POSITION-WISE, and `Block.forward`
mixes positions ONLY via attention. So the shipped bilinear cross-term probe — which feeds gene g into
one branch and gene h into the other — computes something the forward pass never evaluates, and
measurably so: it correlates +0.015 / -0.021 with the model's actual causal behaviour (in-silico KO).
This script instead scores the path the model really has.

    edge(g->h) = sum_L sum_heads  a^{L,head}_{h<-g} * < grad_{ao^L_h} yhat_h , W_O^head W_V^head x_g >

Three factors, each answering a different question:
  a_{h<-g}          did information move from g to h?
  W_O W_V x_g       WHAT moved (the OV circuit's output vector)
  grad yhat_h       did it matter for predicting h?

Raw attention (already tested, ~co-expression) is only the first factor. The other two are what make
this a causal-contribution score rather than a routing statistic.

ISOLATING THE DIRECT PATH — and why this also fixes post-LN. This model is post-LN
(`norm1(x + attn(x))`), so there is no clean linear residual stream to decompose by hand. Instead we
DETACH the attention outputs of every layer AFTER L. Gradient then flows from yhat_h back to layer L
only through position-local operations (residual + FFN + decoder), which is exactly the definition of
the direct path, and autograd handles the LayerNorms correctly. One forward+backward per layer.

Direction is native: a[h,g] is how much the DESTINATION h attends to the SOURCE g, so the score is
asymmetric by construction — unlike the symmetrised cross-term, whose |S-S^T| was 0.0000 exactly.

Outputs `edge` (TF x pool, summed over cells) and `count`, plus per-layer slices so 2-step composition
g -> m -> h can be built later without re-running the model.
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


def forward_direct(m, gid, vb, pad, L_target):
    """Forward capturing layer L_target's attention, with all LATER attention detached so the
    gradient carries only the direct (position-local) path back to it."""
    x = m.gene_emb(gid) + m.val_emb(vb)
    cap = {}
    for Li, blk in enumerate(m.blocks):
        att = blk.attn
        B, T, _ = x.shape
        q = att.Wq(x).view(B, T, att.h, att.dh).transpose(1, 2)
        k = att.Wk(x).view(B, T, att.h, att.dh).transpose(1, 2)
        v = att.Wv(x).view(B, T, att.h, att.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
        s = s.masked_fill(pad[:, None, None, :], 0.0)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        ao = att.Wo((a @ v).transpose(1, 2).reshape(B, T, att.d))
        if Li == L_target:
            ao.retain_grad()
            cap["a"] = a.detach(); cap["v"] = v.detach(); cap["ao"] = ao
        elif Li > L_target:
            ao = ao.detach()          # block later position-mixing -> direct path only
        x = blk.norm1(x + ao)
        x = blk.norm2(x + blk.ffn(x))
    return m.dec(x).squeeze(-1), cap


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--cells", type=int, default=192); ap.add_argument("--batch", type=int, default=4)
    ap.add_argument("--layers", default="", help="comma list; default all")
    ap.add_argument("--per-layer", action="store_true", help="also save the per-layer tensor")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available()
                                                    else "cpu")
    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    T_, P = len(tfs), len(pool)
    row = {t: i for i, t in enumerate(tfs)}; col = {g: j for j, g in enumerate(pool)}
    vid2sym = {scv[s]: s for s in set(pool) | set(tfs) if s in scv}

    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); del ck
    NL, dm, nh = c["layers"], c["d"], c["heads"]
    dh = dm // nh
    layers = [int(x) for x in args.layers.split(",")] if args.layers else list(range(NL))
    print(f"[circ] d={dm} L={NL} heads={nh} | {T_}x{P} | {args.cells} cells | {dev}", flush=True)

    nC = min(args.cells, o_gid.shape[0])
    gg = torch.from_numpy(o_gid[:nC].astype(np.int64))
    vv = torch.from_numpy(o_val[:nC]).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n[:nC].astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)

    pos2row, pos2col = [], []
    for i in range(nC):
        r, cc = {}, {}
        for p in range(int(o_n[i])):
            s = vid2sym.get(int(o_gid[i, p]))
            if s is None:
                continue
            if s in row:
                r[p] = row[s]
            if s in col:
                cc[p] = col[s]
        pos2row.append(r); pos2col.append(cc)

    EDGE = np.zeros((T_, P), np.float64)
    CNT = np.zeros((T_, P), np.float64)
    PER = np.zeros((len(layers), T_, P), np.float32) if args.per_layer else None

    for li, L in enumerate(layers):
        acc = np.zeros((T_, P), np.float64)
        for b0 in range(0, nC, args.batch):
            sl = slice(b0, min(b0 + args.batch, nC))
            gid = gg[sl].to(dev); vb = vv[sl].to(dev); pad = padm[sl].to(dev)
            m.zero_grad(set_to_none=True)
            yhat, cap = forward_direct(m, gid, vb, pad, L)
            (yhat * (~pad).float()).sum().backward()
            G = cap["ao"].grad                                   # (B,T,d)
            a = cap["a"]; v = cap["v"]                           # (B,H,T,T), (B,H,T,dh)
            Wo = m.blocks[L].attn.Wo.weight                      # (d, d)
            B_, T2, _ = G.shape
            # project the output-side gradient into each head's OV subspace
            Gh = torch.stack([G @ Wo[:, i * dh:(i + 1) * dh] for i in range(nh)], 1)  # (B,H,T,dh)
            dot = torch.einsum("bhtd,bhsd->bhts", Gh, v)         # (B,H,dest,src)
            contrib = (a * dot).sum(1)                           # sum heads -> (B,dest,src)
            cnp = contrib.detach().float().cpu().numpy()
            for bb in range(B_):
                i = b0 + bb
                # SOURCE g must be a TF (row), DESTINATION h a pool gene (col): edge g->h
                src = [(p, q) for p, q in pos2row[i].items()]
                dst = [(p, q) for p, q in pos2col[i].items()]
                if not src or not dst:
                    continue
                sp = np.array([p for p, _ in src]); sr = np.array([q for _, q in src])
                dp = np.array([p for p, _ in dst]); dc = np.array([q for _, q in dst])
                blk = cnp[bb][np.ix_(dp, sp)].T                  # (n_src, n_dst)
                rr, cc2 = np.meshgrid(sr, dc, indexing="ij")
                np.add.at(acc, (rr.ravel(), cc2.ravel()), blk.ravel())
                if li == 0:
                    np.add.at(CNT, (rr.ravel(), cc2.ravel()), 1.0)
            del cap, G, a, v, Gh, dot, contrib
        EDGE += acc
        if PER is not None:
            PER[li] = acc.astype(np.float32)
        print(f"  layer {L} done", flush=True)

    den = np.maximum(CNT, 1.0)
    out = dict(edge=(EDGE / den).astype(np.float32), count=CNT.astype(np.float32),
               layers=np.array(layers))
    if PER is not None:
        out["per_layer"] = (PER / den[None]).astype(np.float32)
    np.savez_compressed(args.out, **out)
    print(f"[circ] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
