"""Part 14f — is there regulatory signal in the 1M model's ATTENTION? (2026-07-25)

The third part of the model (after static-embedding cosine=chance and FFN-interaction=~0.52). scGPT's own GRN
method reads attention between gene tokens, so this is the natural place to look. For each pair of ENETS2 genes
we aggregate the sqnorm-attention weight (a = s^2/sum s^2) over cells+heads into a directed gene x gene score,
per layer, then evaluate it as a TF->target edge predictor:
  RAW      mean-per-TF AUROC, universal-target negatives (Figure-1 protocol)  -- but attention tracks co-expression
  MATCHED  co-expression-matched negatives (the honest null)                  -- does attention beat co-expression?
directions: TF->target (query=TF), target->TF, symmetric.

Runs LOCALLY on results_1M/scratch_bilinear_1M.pt + the local 71k cache (same scGPT vocab/binning).
"""
import os, sys, json, math, argparse
from collections import defaultdict
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
EXCLUDE_TFS = {"CTCF", "RAD21", "SMC3", "POLR2A", "TBP", "TAF1", "TAF7", "EP300", "CREBBP", "BRD4",
               "HDAC1", "HDAC2", "HDAC6", "SIRT6", "KDM1A", "EZH2", "SUZ12", "PHF8", "RCOR1",
               "SIN3A", "SIN3B", "CHD1", "CHD2"}
MIN_CO = 3          # min cell co-occurrence for a gene pair to be scored
MATCH_WIN = 40


@torch.no_grad()
def forward_capture_attn(model, gid, vbin, pad):
    """replicate the block forward exactly, capturing per-layer attention a (B,h,L,L)."""
    x = model.gene_emb(gid) + model.val_emb(vbin)
    attns = []
    for blk in model.blocks:
        att = blk.attn
        B, L, _ = x.shape
        q = att.Wq(x).view(B, L, att.h, att.dh).transpose(1, 2)
        k = att.Wk(x).view(B, L, att.h, att.dh).transpose(1, 2)
        v = att.Wv(x).view(B, L, att.h, att.dh).transpose(1, 2)
        s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
        s = s.masked_fill(pad[:, None, None, :], 0.0)
        a = s * s
        a = a / (a.sum(-1, keepdim=True) + 1e-6)
        attns.append(a.mean(1).cpu().numpy())              # mean over heads -> (B,L,L)
        out = att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d))
        x1 = blk.norm1(x + out)
        x = blk.norm2(x1 + blk.ffn(x1))
    return attns


def mean_per_tf(score_fn, tf2t, pool_syms, min_pos=3):
    poolset = set(pool_syms); aur = []
    for tf, tgts in tf2t.items():
        pos = tgts & poolset
        if len(pos) < min_pos or len(pool_syms) - len(pos) < 3:
            continue
        s, mask = score_fn(tf, pool_syms)
        if s is None or mask.sum() < min_pos + 3:
            continue
        labels = np.array([1 if g in pos else 0 for g in pool_syms])[mask]
        if labels.sum() < min_pos or (1 - labels).sum() < 3:
            continue
        aur.append(roc_auc_score(labels, s[mask]))
    return (float(np.mean(aur)), len(aur)) if aur else (float("nan"), 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default=os.path.join(HERE, "results_1M", "scratch_bilinear_1M.pt"))
    ap.add_argument("--vocab", default=os.path.join(HERE, "vocab.json"))
    ap.add_argument("--enets2", default=os.path.join(HERE, "enets2_edges.tsv"))
    ap.add_argument("--cache", default="/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/"
                                       "codebase/route_a/scgpt/ckpt/scratch_data_512_120000.pt")
    ap.add_argument("--cells", type=int, default=500)
    ap.add_argument("--out", default=os.path.join(HERE, "results_1M", "attn_grn.json"))
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")
    vocab = json.load(open(args.vocab)); V = len(vocab)
    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    model = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}  # torch.compile prefixes keys
    model.load_state_dict(sd); model.to(dev).eval()
    NL = len(model.blocks)

    import csv
    tf2t = defaultdict(set)
    with open(args.enets2) as f:
        rd = csv.reader(f, delimiter="\t"); h = next(rd); ti, gi = h.index("tf"), h.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in vocab and b in vocab and a not in EXCLUDE_TFS and vocab[a] != vocab[b]:
                tf2t[a].add(b)
    univ = sorted({t for ts in tf2t.values() for t in ts})
    ens_syms = sorted(set(univ) | set(tf2t))
    ens_ids = [vocab[g] for g in ens_syms]
    id2gi = {vid: j for j, vid in enumerate(ens_ids)}
    G = len(ens_ids)
    print(f"[attn] {len(tf2t)} seq-TFs, {len(univ)} univ targets, {G} ENETS2 genes; dev={dev}", flush=True)

    # ---- extract attention + build co-expression over ENETS2 genes from the same cells ----
    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    perm = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(0))[:Nc]
    ATT = [np.zeros((G, G), np.float64) for _ in range(NL)]
    CNT = np.zeros((G, G), np.float64)
    Mexp = np.zeros((Nc, G), np.float32)                     # cell x ENETS2-gene binned value (for co-exp)
    B = 8
    for bi in range(0, Nc, B):
        idx = perm[bi:bi + B]
        gid = data["gid"][idx].long().to(dev); val = data["val"][idx].to(dev); n = data["n"][idx].to(dev)
        L = gid.shape[1]; pad = torch.arange(L, device=dev)[None, :] >= n[:, None]
        vbin = val.clamp(0, N_BINS - 1).long(); vbin = torch.where(pad, torch.full_like(vbin, N_BINS + 1), vbin)
        attns = forward_capture_attn(model, gid, vbin, pad)
        gidc = gid.cpu().numpy(); valc = val.cpu().numpy(); nc = n.cpu().numpy()
        for bb in range(len(idx)):
            k = int(nc[bb]); gg = gidc[bb, :k]
            pos = [p for p in range(k) if int(gg[p]) in id2gi]
            gi_idx = np.array([id2gi[int(gg[p])] for p in pos])
            if len(pos) < 2:
                continue
            for p, j in zip(pos, gi_idx):
                Mexp[bi + bb, j] = valc[bb, p]
            rr, cc = np.meshgrid(gi_idx, gi_idx, indexing="ij")
            posa = np.array(pos)
            for L_ in range(NL):
                sub = attns[L_][bb][np.ix_(posa, posa)]      # (k,k) mean-head attention
                np.add.at(ATT[L_], (rr.ravel(), cc.ravel()), sub.ravel())
            np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
        if bi % 80 == 0:
            print(f"[attn] {bi}/{Nc} cells", flush=True)

    Mc = (Mexp - Mexp.mean(0)) / (Mexp.std(0) + 1e-8)
    COEX = (Mc.T @ Mc) / Nc                                   # gene-gene co-expression over ENETS2 genes
    cocount = np.maximum(CNT, 1.0)

    def score_dir(Smat):
        def fn(tf, pool):
            ti_ = id2gi[vocab[tf]]
            s = Smat[ti_, [id2gi[vocab[g]] for g in pool]]
            mask = CNT[ti_, [id2gi[vocab[g]] for g in pool]] >= MIN_CO
            return s, mask
        return fn

    out = {"n_cells": int(Nc), "layers": {}}
    print("\n[attn] === attention-as-GRN, per layer (raw | matched), directions ===", flush=True)
    best = None
    for L_ in range(NL):
        S = ATT[L_] / cocount
        Ssym = 0.5 * (S + S.T)
        rec = {}
        for dname, Smat in [("fwd", S), ("rev", S.T), ("sym", Ssym)]:
            raw, nraw = mean_per_tf(score_dir(Smat), tf2t, [g for g in univ if g in vocab])
            rec[dname] = dict(raw=raw, n_tf=nraw)
        # matched null on the best raw direction
        out["layers"][L_] = rec
        braw = max(rec.values(), key=lambda r: (r["raw"] if not np.isnan(r["raw"]) else 0))["raw"]
        print(f"[attn] L{L_}: raw fwd={rec['fwd']['raw']:.3f} rev={rec['rev']['raw']:.3f} "
              f"sym={rec['sym']['raw']:.3f} (n_tf~{rec['fwd']['n_tf']})", flush=True)
        if best is None or (not np.isnan(braw) and braw > best[1]):
            best = (L_, braw)

    # ---- PER-LAYER matched (fwd) + mean-across-layers with a proper permutation null ----
    # matched pos/neg gene sets are fixed across layers (CNT and COEX are layer-independent); only the
    # attention SCORE changes per layer. So build the sets once, score every layer, average -> robust
    # (no best-of-selection). Null: permute within-TF labels once and recompute the whole mean.
    rng = np.random.default_rng(0); poolset = set(univ)
    tf_sets = []                                            # (tf_row, pos_cols, neg_cols)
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
    base_labels = [np.r_[np.ones(len(pc)), np.zeros(len(nc))] for _, pc, nc in tf_sets]

    def layer_matched(Smat, labels):
        return float(np.mean([roc_auc_score(labels[k], np.r_[Smat[ti_, pc], Smat[ti_, nc]])
                              for k, (ti_, pc, nc) in enumerate(tf_sets)]))
    per_layer = [layer_matched(Smats[L], base_labels) for L in range(NL)]
    mean_matched = float(np.mean(per_layer))
    N_PERM = 500
    null = np.empty(N_PERM)
    for pi in range(N_PERM):
        pl = [rng.permutation(y) for y in base_labels]
        null[pi] = np.mean([layer_matched(Smats[L], pl) for L in range(NL)])
    p = float((np.sum(null >= mean_matched) + 1) / (N_PERM + 1))
    z = (mean_matched - null.mean()) / (null.std() + 1e-9)
    print(f"\n[attn] per-layer matched (fwd): " + " ".join(f"{v:.3f}" for v in per_layer), flush=True)
    print(f"[attn] MEAN-across-layers matched (fwd) = {mean_matched:.4f} "
          f"(n_tf={len(tf_sets)}, null {null.mean():.3f}+-{null.std():.3f}, z={z:.2f}, p={p:.3f})", flush=True)
    out["per_layer_matched_fwd"] = per_layer
    out["mean_matched_fwd"] = dict(mean=mean_matched, null_mean=float(null.mean()),
                                   null_sd=float(null.std()), z=float(z), p=p, n_tf=len(tf_sets))
    out["best"] = dict(layer=best[0], raw=best[1])
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"[attn] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
