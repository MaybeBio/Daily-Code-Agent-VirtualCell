"""Attention-GRN on the GPL-trained tensor model, IDENTICAL protocol to route_a attn_grn.py (mean-across-layers
matched fwd, per-layer + permutation null). Captures the RoPE-sqnorm-causal attention. Because attention is
causal over a RANDOM permutation, aggregating over cells covers all gene pairs (query gene attends to key gene
whenever it lands later in the permutation). This is the headline test: does GPL break our 0.525 ceiling?
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from gpl_model import GPLTensor, build_rope, apply_rope  # noqa: E402

EXCLUDE_TFS = {"CTCF", "RAD21", "SMC3", "POLR2A", "TBP", "TAF1", "TAF7", "EP300", "CREBBP", "BRD4",
               "HDAC1", "HDAC2", "HDAC6", "SIRT6", "KDM1A", "EZH2", "SUZ12", "PHF8", "RCOR1",
               "SIN3A", "SIN3B", "CHD1", "CHD2"}
MIN_CO = 3; MATCH_WIN = 40


@torch.no_grad()
def capture_attn(model, gid, ranks, pad):
    """replicate GPLBlock forward, capturing per-layer mean-head sqnorm attention (B,L,L)."""
    import math
    x = model.gene_emb(gid)
    cos, sin = build_rope(model.d // model.nh, ranks)
    B, L, _ = x.shape
    causal = torch.triu(torch.ones(L, L, device=x.device, dtype=torch.bool), diagonal=1)
    attns = []
    for blk in model.blocks:
        att = blk.attn
        q = att.Wq(x).view(B, L, att.h, att.dh).transpose(1, 2)
        k = att.Wk(x).view(B, L, att.h, att.dh).transpose(1, 2)
        v = att.Wv(x).view(B, L, att.h, att.dh).transpose(1, 2)
        q = apply_rope(q, cos, sin); k = apply_rope(k, cos, sin)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
        s = s.masked_fill(causal[None, None] | pad[:, None, None, :], 0.0)
        a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
        attns.append(a.mean(1).cpu().numpy())
        out = att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d))
        x1 = blk.norm1(x + out); x = blk.norm2(x1 + blk.ffn(x1))
    return attns


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--enets2", required=True); ap.add_argument("--cache", required=True)
    ap.add_argument("--cells", type=int, default=800); ap.add_argument("--out", default="gpl_attn.json")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")
    vocab = json.load(open(args.vocab)); V = len(vocab)
    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    model = GPLTensor(V, c["d"], c["layers"], c["heads"], c["dff"]); model.load_state_dict(ck["model"])
    model.to(dev).eval(); NL = c["layers"]

    import csv
    tf2t = defaultdict(set)
    with open(args.enets2) as f:
        rd = csv.reader(f, delimiter="\t"); h = next(rd); ti, gi = h.index("tf"), h.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in vocab and b in vocab and a not in EXCLUDE_TFS and vocab[a] != vocab[b]:
                tf2t[a].add(b)
    univ = sorted({t for ts in tf2t.values() for t in ts})
    ens_ids = [vocab[g] for g in sorted(set(univ) | set(tf2t))]
    id2gi = {vid: j for j, vid in enumerate(ens_ids)}; G = len(ens_ids)
    print(f"[gpl-attn] {len(tf2t)} seq-TFs, {len(univ)} univ, {G} genes; dev={dev}", flush=True)

    data = torch.load(args.cache); Nc = min(args.cells, data["gid"].shape[0]); maxlen = data["gid"].shape[1]
    rng = np.random.default_rng(0)
    perm = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(0))[:Nc]
    ATT = [np.zeros((G, G), np.float64) for _ in range(NL)]; CNT = np.zeros((G, G), np.float64)
    Mexp = np.zeros((Nc, G), np.float32)
    B = 8
    gidA = data["gid"].numpy(); valA = data["val"].numpy(); nA = data["n"].numpy()
    for bi in range(0, Nc, B):
        ii = perm[bi:bi + B].numpy()
        Bc = len(ii)
        gid_in = np.zeros((Bc, maxlen), np.int64); ranks = np.zeros((Bc, maxlen), np.int64)
        pad = np.ones((Bc, maxlen), bool)
        for r, ci in enumerate(ii):
            nb = int(nA[ci]); pm = rng.permutation(nb)
            gid_in[r, :nb] = gidA[ci, :nb][pm]; ranks[r, :nb] = pm; pad[r, :nb] = False
        attns = capture_attn(model, torch.from_numpy(gid_in).to(dev), torch.from_numpy(ranks).to(dev),
                             torch.from_numpy(pad).to(dev))
        for r, ci in enumerate(ii):
            nb = int(nA[ci]); gg = gid_in[r, :nb]
            pos = [p for p in range(nb) if int(gg[p]) in id2gi]
            if len(pos) < 2:
                continue
            gidx = np.array([id2gi[int(gg[p])] for p in pos]); posa = np.array(pos)
            # co-expression matrix from the unpermuted binned values (aligned gid/val)
            for t in range(nb):
                jj_ = id2gi.get(int(gidA[ci, t]))
                if jj_ is not None:
                    Mexp[bi + r, jj_] = valA[ci, t]
            rr, cc = np.meshgrid(gidx, gidx, indexing="ij")
            for L_ in range(NL):
                np.add.at(ATT[L_], (rr.ravel(), cc.ravel()), attns[L_][r][np.ix_(posa, posa)].ravel())
            np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
        if bi % 80 == 0:
            print(f"[gpl-attn] {bi}/{Nc}", flush=True)

    Mc = (Mexp - Mexp.mean(0)) / (Mexp.std(0) + 1e-8); COEX = (Mc.T @ Mc) / Nc; cocount = np.maximum(CNT, 1.0)
    poolset = set(univ); tf_sets = []
    for tf, tgts in tf2t.items():
        ti_ = id2gi[vocab[tf]]
        pos = [g for g in sorted(tgts & poolset) if CNT[ti_, id2gi[vocab[g]]] >= MIN_CO]
        nt = [g for g in univ if g not in tgts and g != tf and CNT[ti_, id2gi[vocab[g]]] >= MIN_CO]
        if len(pos) < 3 or len(nt) < 3:
            continue
        co_pos = np.array([COEX[ti_, id2gi[vocab[g]]] for g in pos])
        co_nt = np.array([COEX[ti_, id2gi[vocab[g]]] for g in nt]); order = np.argsort(co_nt); cs = co_nt[order]
        mneg, used = [], set()
        for cpv in co_pos:
            j = int(np.searchsorted(cs, cpv))
            for jj in range(max(0, j - MATCH_WIN), min(len(order), j + MATCH_WIN)):
                kk = int(order[jj])
                if kk not in used:
                    used.add(kk); mneg.append(nt[kk]); break
        if len(mneg) < 3:
            continue
        pc = [id2gi[vocab[g]] for g in pos[:len(mneg)]]; nc = [id2gi[vocab[g]] for g in mneg]
        tf_sets.append((ti_, pc, nc))
    Smats = [ATT[L] / cocount for L in range(NL)]
    base = [np.r_[np.ones(len(pc)), np.zeros(len(nc))] for _, pc, nc in tf_sets]

    def lm(Smat, labs):
        return float(np.mean([roc_auc_score(labs[k], np.r_[Smat[t_, pc], Smat[t_, nc]])
                              for k, (t_, pc, nc) in enumerate(tf_sets)]))
    per_layer = [lm(Smats[L], base) for L in range(NL)]
    mean_m = float(np.mean(per_layer)); rng2 = np.random.default_rng(0)
    null = np.array([np.mean([lm(Smats[L], [rng2.permutation(y) for y in base]) for L in range(NL)]) for _ in range(500)])
    p = float((np.sum(null >= mean_m) + 1) / 501); z = (mean_m - null.mean()) / (null.std() + 1e-9)
    print(f"\n[gpl-attn] per-layer matched(fwd): " + " ".join(f"{v:.3f}" for v in per_layer), flush=True)
    print(f"[gpl-attn] MEAN-across-layers matched(fwd) = {mean_m:.4f} (n_tf={len(tf_sets)}, "
          f"null {null.mean():.3f}+-{null.std():.3f}, z={z:.2f}, p={p:.3f})  [ours prior ceiling ~0.525; scGPT 0.526]", flush=True)
    json.dump(dict(per_layer=per_layer, mean_matched=mean_m, z=float(z), p=p, n_tf=len(tf_sets)),
              open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
