"""Is EXPRESSION-FREE attention a better GRN probe than the real thing?

Discovered by accident: the GPL adapter dropped RoPE, and since GPLTensor has no value embedding that
made its forward expression-free — yet it scored 0.6452 with the layer combiner, nominally the best
number in the 10-model table. That is a mislabelled probe, not an invalid one: it uses only the
model's own weights, it was scored on the benchmark's own matched sets, and the gates pass.

So the question is whether "run the model with expression removed, read the attention" is a good probe
in general, or a GPL quirk. This runs it on OUR architecture, where the value embedding is separable:

    x = gene_emb(gid)                     instead of    gene_emb(gid) + val_emb(vbin)

Everything downstream is unchanged, so the only difference from the standard attention probe is that
the model no longer knows how much of each gene is present — only which genes are present. Note the
result stays cell-dependent through composition (which genes co-occur, and the sqnorm denominator),
so this is "expression-free", not "context-free".

WHY THIS MIGHT WIN FOR THE WRONG REASON: DoRothEA/TRRUST edges are themselves context-free — one
network for all cell types. A probe that cannot express context-specificity therefore cannot be
penalised for missing it, and may be structurally favoured by this ground truth. Any win here should
be checked against a context-aware benchmark before it is believed.
"""
import os, sys, json, math, argparse
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402
from unified_grn import SEED  # noqa: E402


@torch.no_grad()
def run(m, gid, vb, pad, use_values):
    x = m.gene_emb(gid) + (m.val_emb(vb) if use_values else 0)
    outs = []
    B, L, _ = x.shape
    for blk in m.blocks:
        att = blk.attn
        q = att.Wq(x).view(B, L, att.h, att.dh).transpose(1, 2)
        k = att.Wk(x).view(B, L, att.h, att.dh).transpose(1, 2)
        v = att.Wv(x).view(B, L, att.h, att.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
        s = s.masked_fill(pad[:, None, None, :], 0.0)
        a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
        outs.append(a.mean(1).float().cpu().numpy())
        x1 = blk.norm1(x + att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d)))
        x = blk.norm2(x1 + blk.ffn(x1))
    return outs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--values", default="off", choices=["off", "on"],
                    help="'on' reproduces the standard attention probe, as a control")
    ap.add_argument("--batch", type=int, default=4); ap.add_argument("--device", default=None)
    args = ap.parse_args()
    dev = args.device or ("cuda" if torch.cuda.is_available() else "mps")

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    row = {t: i for i, t in enumerate(tfs)}; col = {g: j for j, g in enumerate(pool)}
    vid2sym = {scv[s]: s for s in set(pool) | set(tfs) if s in scv}

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); NL = c["layers"]; del ck
    print(f"[ef] {os.path.basename(args.ckpt)} values={args.values} layers={NL}", flush=True)

    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    N, L = o_gid.shape
    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(L)[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)

    ATT = [np.zeros((T, P)) for _ in range(NL)]; CNT = np.zeros((T, P))
    for b0 in range(0, N, args.batch):
        sl = slice(b0, min(b0 + args.batch, N))
        A = run(m, gg[sl].to(dev), vv[sl].to(dev), padm[sl].to(dev), args.values == "on")
        for i in range(A[0].shape[0]):
            gi = b0 + i; n = int(nn_[gi])
            syms = [vid2sym.get(int(gg[gi, p])) for p in range(n)]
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
    np.savez_compressed(args.out, attention=np.stack([a / den for a in ATT]).astype(np.float32),
                        cnt=CNT.astype(np.float32))
    print(f"[ef] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
