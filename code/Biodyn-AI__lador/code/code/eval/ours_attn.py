"""Attention TF->target matrices for OUR architecture, standalone (for the YCluster).

Exists because `cross_model_attention.py` cannot run on the cluster: it loads the Geneformer token
pickles at module scope, and those are not there. This reproduces EXACTLY the ours-path of that
script — same sqnorm attention, same head-mean, same accumulate()/CNT normalisation — so the matrix
it writes is directly comparable to the mats/*.npz produced locally. Any drift here silently makes
ours1.13B non-comparable to every other row of the task-level table, so the forward and the
accumulation are copied verbatim rather than re-derived.

  python ours_attn.py --prep aging_prep.npz --ckpt /data/ckpt_mirror_1p13B.pt \
      --vocab vocab.json --out ours1.13B.npz
"""
import os, sys, json, math, argparse
import numpy as np, torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402


@torch.no_grad()
def layer_attn(m, gid, vbin, pad):
    """Verbatim from cross_model_attention.OursAdapterNative.attn — sqnorm attention, head-mean."""
    x = m.gene_emb(gid) + m.val_emb(vbin)
    outs = []
    for blk in m.blocks:
        att = blk.attn
        B, Ln, _ = x.shape
        q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
        k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
        v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
        s = s.masked_fill(pad[:, None, None, :], 0.0)
        a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
        outs.append(a.mean(1).float().cpu().numpy())
        out = att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d))
        x1 = blk.norm1(x + out)
        x = blk.norm2(x1 + blk.ffn(x1))
    return outs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=4)
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else "cpu"

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    T, P = len(tfs), len(pool)
    row = {t: i for i, t in enumerate(tfs)}; col = {g: j for j, g in enumerate(pool)}
    vid2sym = {scv[s]: s for s in set(pool) | set(tfs) if s in scv}

    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); del ck
    NL = c["layers"]
    print(f"[attn] d={c['d']} L={NL} heads={c['heads']} | {o_gid.shape[0]} cells | {T}x{P} | {dev}",
          flush=True)

    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)

    # per-cell position -> (tf row, pool col), same construction as cross_model_attention.maps()
    pos2row, pos2col = [], []
    for i in range(o_gid.shape[0]):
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

    ATT = [np.zeros((T, P)) for _ in range(NL)]
    CNT = np.zeros((T, P))
    for b0 in range(0, gg.shape[0], args.batch):
        sl = slice(b0, min(b0 + args.batch, gg.shape[0]))
        A = layer_attn(m, gg[sl].to(dev), vv[sl].to(dev), padm[sl].to(dev))
        for bb in range(A[0].shape[0]):
            i = b0 + bb
            tp = [(p, q) for p, q in pos2row[i].items()]
            gp = [(p, q) for p, q in pos2col[i].items()]
            if not tp or not gp:
                continue
            tpa = np.array([p for p, _ in tp]); tra = np.array([q for _, q in tp])
            gpa = np.array([p for p, _ in gp]); gca = np.array([q for _, q in gp])
            rr, ccx = np.meshgrid(tra, gca, indexing="ij")
            np.add.at(CNT, (rr.ravel(), ccx.ravel()), 1.0)
            for Li in range(NL):
                np.add.at(ATT[Li], (rr.ravel(), ccx.ravel()),
                          A[Li][bb][np.ix_(tpa, gpa)].ravel())
        if b0 % 100 == 0:
            print(f"    {b0}/{gg.shape[0]}", flush=True)

    den = np.maximum(CNT, 1.0)
    out = np.stack([(a / den).astype(np.float32) for a in ATT])
    np.savez_compressed(args.out, attention=out, cnt=CNT)
    print(f"[attn] wrote {args.out}  {out.shape}", flush=True)


if __name__ == "__main__":
    main()
