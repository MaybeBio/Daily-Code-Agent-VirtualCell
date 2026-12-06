"""CORRECTED attention-GRN extraction for GPL models.

`cross_model_attention.OursAdapterNative.attn` reimplements a transformer block by hand and, for
kind="gpl", omits BOTH things that make a GPL block a GPL block:

  * RoPE-on-rank applied to q and k (`apply_rope` in gpl_model.RopeSqnormAttn)
  * the causal mask

GPLTensor has NO value embedding — expression enters the model ONLY through the RoPE ranks. Dropping
RoPE therefore means NO EXPRESSION INFORMATION ENTERS AT ALL, and what gets scored is the static,
context-free bilinear form  e_g^T Wq^T Wk e_h  on the trained gene embeddings. That is a real probe,
but it is not the model's attention and it is not comparable to the attention rows of the other
models, all of which use their true forward pass. Every GPL number in the project to date — the
600-cell ENETS2 breadth scan and the 2026-08-06 big-substrate rerun — carries this defect.

This script runs the block exactly as `RopeSqnormAttn.forward` does. Inputs follow
`gpl_tensor/gpl_attn_grn.py`: the token sequence is randomly permuted per cell and `ranks` carries the
ORIGINAL expression rank, matching how `gpl_train.make_batch` fed the model.
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "gpl_tensor"))
from gpl_model import GPLTensor, build_rope, apply_rope  # noqa: E402
from unified_grn import SEED  # noqa: E402


@torch.no_grad()
def block_attn(m, gid, ranks, pad, rope: bool, causal: bool):
    """Per-layer head-mean attention, replicating RopeSqnormAttn.forward when rope/causal are True."""
    x = m.gene_emb(gid)
    cos, sin = build_rope(m.d // m.nh, ranks)
    outs = []
    B, L, _ = x.shape
    caus = torch.triu(torch.ones(L, L, device=x.device, dtype=torch.bool), diagonal=1)
    for blk in m.blocks:
        att = blk.attn
        q = att.Wq(x).view(B, L, att.h, att.dh).transpose(1, 2)
        k = att.Wk(x).view(B, L, att.h, att.dh).transpose(1, 2)
        v = att.Wv(x).view(B, L, att.h, att.dh).transpose(1, 2)
        if rope:
            q = apply_rope(q, cos, sin); k = apply_rope(k, cos, sin)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
        blockm = pad[:, None, None, :].clone()
        if causal:
            blockm = blockm | caus[None, None]
        s = s.masked_fill(blockm, 0.0)
        a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
        outs.append(a.mean(1).float().cpu().numpy())
        # GPLBlock.forward: x = norm1(x + attn(x)); return norm2(x + ffn(x))
        x1 = blk.norm1(x + att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d)))
        x = blk.norm2(x1 + blk.ffn(x1))
    return outs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--mode", default="correct", choices=["correct", "buggy"],
                    help="'buggy' = the no-RoPE/no-causal path. That path turned out to be a probe in "
                         "its own right (expression cannot reach a GPL model except through RoPE), so "
                         "it is kept deliberately, not just to quantify the defect.")
    ap.add_argument("--untrained", action="store_true",
                    help="randomly initialise instead of loading weights — the control that says "
                         "whether the probe reads TRAINING or just architecture")
    ap.add_argument("--batch", type=int, default=4); ap.add_argument("--device", default=None)
    args = ap.parse_args()
    dev = args.device or ("cuda" if torch.cuda.is_available() else "mps")
    rope = causal = (args.mode == "correct")

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    row = {t: i for i, t in enumerate(tfs)}; col = {g: j for j, g in enumerate(pool)}
    vid2sym = {scv[s]: s for s in set(pool) | set(tfs) if s in scv}

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    torch.manual_seed(SEED)
    m = GPLTensor(V, c["d"], c["layers"], c["heads"], c["dff"])
    if not args.untrained:
        m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); NL = c["layers"]; del ck
    print(f"[gpl] {os.path.basename(args.ckpt)} mode={args.mode} rope={rope} causal={causal} "
          f"untrained={args.untrained}", flush=True)

    o_gid, o_n = d["ours_gid"], d["ours_n"]
    N, L = o_gid.shape
    rng = np.random.default_rng(SEED)
    ATT = [np.zeros((T, P)) for _ in range(NL)]; CNT = np.zeros((T, P))
    for b0 in range(0, N, args.batch):
        sl = slice(b0, min(b0 + args.batch, N))
        gb = o_gid[sl]; nb = o_n[sl]
        gid = np.zeros((len(gb), L), np.int64); rk = np.zeros((len(gb), L), np.int64)
        pd = np.ones((len(gb), L), bool); perms = []
        for i in range(len(gb)):
            n = int(nb[i]); pm = rng.permutation(n)
            gid[i, :n] = gb[i, :n][pm]      # permuted order, as in gpl_train.make_batch
            rk[i, :n] = pm                  # ranks carry the ORIGINAL expression rank
            pd[i, :n] = False; perms.append(n)
        A = block_attn(m, torch.from_numpy(gid).to(dev), torch.from_numpy(rk).to(dev),
                       torch.from_numpy(pd).to(dev), rope, causal)
        for i in range(len(gb)):
            n = perms[i]
            syms = [vid2sym.get(int(gid[i, p])) for p in range(n)]
            tp = [(p, row[s]) for p, s in enumerate(syms) if s in row]
            gp = [(p, col[s]) for p, s in enumerate(syms) if s in col]
            if not tp or not gp:
                continue
            tpa = np.array([p for p, _ in tp]); tra = np.array([r for _, r in tp])
            gpa = np.array([p for p, _ in gp]); gca = np.array([cc for _, cc in gp])
            rr, cc2 = np.meshgrid(tra, gca, indexing="ij")
            np.add.at(CNT, (rr.ravel(), cc2.ravel()), 1.0)
            for Li in range(NL):
                np.add.at(ATT[Li], (rr.ravel(), cc2.ravel()), A[Li][i][np.ix_(tpa, gpa)].ravel())
        if b0 % 400 == 0:
            print(f"    {b0}/{N}", flush=True)
    den = np.maximum(CNT, 1.0)
    E = m.gene_emb.weight.detach().float().cpu().numpy()
    E = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
    cos_m = np.array([[float(E[scv[t]] @ E[scv[g]]) if (t in scv and g in scv) else 0.0
                       for g in pool] for t in tfs], np.float32)
    np.savez_compressed(args.out, attention=np.stack([a / den for a in ATT]).astype(np.float32),
                        cnt=CNT.astype(np.float32), cosine=cos_m)
    print(f"[gpl] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
