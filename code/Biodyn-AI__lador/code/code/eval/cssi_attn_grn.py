"""CSSI (Cell-State Stratified Interpretability) applied to our attention-GRN measurement.
Method from arXiv 2602.17532: (1) stratify cells by clustering the MODEL'S OWN cell embeddings,
(2) compute TF->target edge scores WITHIN each stratum, (3) combine across strata (max / mean).
Fixes heterogeneity dilution: pooling diverse cell states washes out state-specific attention
(rho_pool ~ (n1/N)*rho1 -> 0). Our sampling (census-wide, all tissues) is the worst case, so our
pooled ~0.52 attention numbers may be DEFLATED.

THE QUESTION: does stratification recover REGULATION or just sharper CO-EXPRESSION?
So we score every variant under BOTH nulls:
  raw     = universal-target negatives (their regime; where the 1.85x was reported)
  matched = co-expression-matched negatives (our headline; the honest null)
Evaluation ruler is held FIXED (same global co-expression, same TF list, same gene pool) across
pooled / CSSI-max / CSSI-mean, so the only thing that varies is the aggregation.

Also reports top-K F1 (precision@n_pos) for comparability with their top-K metric.

  python cssi_attn_grn.py --ckpt <ckpt> --vocab vocab.json --enets2 enets2_edges.tsv \
      --cache <cache.pt> --cells 1500 --strata 6 --out cssi.json
"""
import os, sys, json, math, argparse, csv
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

EXCLUDE_TFS = {"CTCF", "RAD21", "SMC3", "POLR2A", "TBP", "TAF1", "TAF7", "EP300", "CREBBP", "BRD4",
               "HDAC1", "HDAC2", "HDAC6", "SIRT6", "KDM1A", "EZH2", "SUZ12", "PHF8", "RCOR1",
               "SIN3A", "SIN3B", "CHD1", "CHD2"}
MIN_CO = 3          # min co-occurrence for an entry to be usable
MATCH_WIN = 40


def load_model(ckpt, V, dev):
    ck = torch.load(ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, c.get("kind", "bilinear"), c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict(ck["model"]); m.to(dev).eval()
    return m, c["layers"]


def batch_tensors(data, ii, dev):
    gid = data["gid"][ii].long().to(dev); val = data["val"][ii].to(dev); n = data["n"][ii].to(dev)
    L = gid.shape[1]
    pad = torch.arange(L, device=dev)[None, :] >= n[:, None]
    vbin = val.clamp(0, N_BINS - 1).long()
    vbin = torch.where(pad, torch.full_like(vbin, N_BINS + 1), vbin)
    return gid, vbin, pad, n


@torch.no_grad()
def cell_embeddings(model, data, idx, dev, batch=8):
    """mean-pooled final-layer hidden state per cell -> (Nc,d), for stratification."""
    out = []
    for b in range(0, len(idx), batch):
        gid, vbin, pad, _ = batch_tensors(data, idx[b:b + batch], dev)
        x = model.gene_emb(gid) + model.val_emb(vbin)
        for blk in model.blocks:
            x = blk(x, pad)
        m = (~pad).float().unsqueeze(-1)
        out.append(((x * m).sum(1) / m.sum(1).clamp(min=1)).float().cpu())
    return torch.cat(out).numpy()


@torch.no_grad()
def capture_attn(model, gid, vbin, pad):
    """per-layer mean-head sqnorm attention (B,L,L), replicating the block forward."""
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
        a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
        attns.append(a.mean(1).float().cpu().numpy())
        out = att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d))
        x1 = blk.norm1(x + out); x = blk.norm2(x1 + blk.ffn(x1))
    return attns


def score_matrix(S, valid, tf_names, tf_row, gene_cols, tf2t, COEX, rng, n_perm=0):
    """Score a (n_tf,G) edge-score matrix. Returns dict(raw, matched, topk_f1, n_tf_*)."""
    raw_a, mat_a, f1s = [], [], []
    per_tf_sets = []
    for tf in tf_names:
        r = tf_row[tf]
        ok = valid[r]
        pos_cols = [gene_cols[g] for g in tf2t[tf] if g in gene_cols and ok[gene_cols[g]]]
        neg_cols = [c for g, c in gene_cols.items() if g not in tf2t[tf] and ok[c]]
        if len(pos_cols) < 3 or len(neg_cols) < 3:
            continue
        sp = S[r, pos_cols]; sn = S[r, neg_cols]
        if not (np.all(np.isfinite(sp)) and np.all(np.isfinite(sn))):
            continue
        # RAW: positives vs all valid non-targets
        raw_a.append(roc_auc_score(np.r_[np.ones(len(sp)), np.zeros(len(sn))], np.r_[sp, sn]))
        # top-K F1 with K = n_pos  (precision@n_pos == recall == F1)
        allc = np.r_[pos_cols, neg_cols]; alls = np.r_[sp, sn]
        K = len(pos_cols)
        topk = set(allc[np.argsort(-alls)[:K]].tolist())
        f1s.append(len(topk & set(pos_cols)) / max(1, K))
        # MATCHED: co-expression-matched negatives (same ruler as our pooled analysis)
        co_p = COEX[r, pos_cols]; co_n = COEX[r, neg_cols]
        order = np.argsort(co_n); cs = co_n[order]
        mneg, used = [], set()
        for c in co_p:
            j = int(np.searchsorted(cs, c))
            for jj in range(max(0, j - MATCH_WIN), min(len(order), j + MATCH_WIN)):
                kk = int(order[jj])
                if kk not in used:
                    used.add(kk); mneg.append(neg_cols[kk]); break
        if len(mneg) >= 3:
            npos = min(len(pos_cols), len(mneg))
            smp = S[r, pos_cols[:npos]]; smn = S[r, mneg[:npos]]
            y = np.r_[np.ones(npos), np.zeros(npos)]
            mat_a.append(roc_auc_score(y, np.r_[smp, smn]))
            per_tf_sets.append((np.r_[smp, smn], y))
    out = dict(raw=float(np.mean(raw_a)) if raw_a else float("nan"),
               matched=float(np.mean(mat_a)) if mat_a else float("nan"),
               topk_f1=float(np.mean(f1s)) if f1s else float("nan"),
               n_tf=len(raw_a), n_tf_matched=len(mat_a))
    if n_perm and per_tf_sets:
        obs = out["matched"]
        null = np.array([np.mean([roc_auc_score(rng.permutation(y), s) for s, y in per_tf_sets])
                         for _ in range(n_perm)])
        out["matched_null"] = float(null.mean()); out["matched_sd"] = float(null.std())
        out["matched_z"] = float((obs - null.mean()) / (null.std() + 1e-9))
        out["matched_p"] = float((np.sum(null >= obs) + 1) / (n_perm + 1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--enets2", required=True); ap.add_argument("--cache", required=True)
    ap.add_argument("--cells", type=int, default=1500); ap.add_argument("--strata", type=int, default=6)
    ap.add_argument("--out", required=True); ap.add_argument("--perm", type=int, default=300)
    args = ap.parse_args()
    dev = "mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available() else "cpu")
    vocab = json.load(open(args.vocab)); V = len(vocab)
    model, NL = load_model(args.ckpt, V, dev)

    # ---- ENETS2 ground truth ----
    tf2t = defaultdict(set)
    with open(args.enets2) as f:
        rd = csv.reader(f, delimiter="\t"); h = next(rd); ti, gi = h.index("tf"), h.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in vocab and b in vocab and a not in EXCLUDE_TFS and vocab[a] != vocab[b]:
                tf2t[a].add(b)
    univ = sorted({t for ts in tf2t.values() for t in ts if t in vocab})
    gene_cols = {g: j for j, g in enumerate(univ)}          # scored gene pool (columns)
    G = len(univ)
    tf_names = [tf for tf in sorted(tf2t) if tf in vocab]
    tf_row = {tf: i for i, tf in enumerate(tf_names)}
    n_tf = len(tf_names)
    vid2col = {vocab[g]: c for g, c in gene_cols.items()}
    vid2tfrow = {vocab[tf]: r for tf, r in tf_row.items()}
    print(f"[cssi] {n_tf} seq-TFs x {G} target pool; layers={NL}; dev={dev}", flush=True)

    # ---- pass 1: embeddings -> strata ----
    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    idx = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(0))[:Nc]
    E = cell_embeddings(model, data, idx, dev)
    K = args.strata
    try:
        import scanpy as sc, anndata as ad
        A = ad.AnnData(E); sc.pp.neighbors(A, n_neighbors=15, use_rep="X")
        res = 1.0
        for _ in range(12):                                 # tune resolution toward K communities
            sc.tl.leiden(A, resolution=res, key_added="l", flavor="igraph", n_iterations=2)
            k = A.obs["l"].nunique()
            if k == K:
                break
            res *= 0.75 if k > K else 1.35
        lab = A.obs["l"].astype(int).to_numpy(); how = f"leiden(res={res:.2f})"
    except Exception as e:
        from sklearn.cluster import KMeans
        lab = KMeans(n_clusters=K, random_state=0, n_init=10).fit_predict(E); how = f"kmeans (leiden NA: {type(e).__name__})"
    K = int(lab.max()) + 1
    sizes = np.bincount(lab, minlength=K)
    print(f"[cssi] strata via {how}: K={K}, sizes={sizes.tolist()}", flush=True)
    # CRITICAL CONTROL: random strata of the SAME sizes. CSSI-max takes a max over K strata, which
    # inflates any score by selection alone. If random strata reproduce the gain, it is a max-selection
    # artifact, NOT cell-state biology. Accumulated in the same pass.
    lab_rand = np.random.default_rng(1).permutation(lab)

    # ---- pass 2: per-stratum attention (TF rows only) + expression ----
    ATT = np.zeros((NL, K, n_tf, G), np.float32); CNT = np.zeros((K, n_tf, G), np.float32)
    ATT_R = np.zeros((NL, K, n_tf, G), np.float32); CNT_R = np.zeros((K, n_tf, G), np.float32)
    Mexp = np.zeros((Nc, G), np.float32)
    gidA = data["gid"].numpy(); valA = data["val"].numpy(); nA = data["n"].numpy()
    B = 8
    for b0 in range(0, Nc, B):
        ii = idx[b0:b0 + B]
        gid, vbin, pad, _ = batch_tensors(data, ii, dev)
        attns = capture_attn(model, gid, vbin, pad)
        for r_, ci in enumerate(ii.numpy()):
            nb = int(nA[ci]); gg = gidA[ci, :nb]; kk = int(lab[b0 + r_])
            for t in range(nb):                                     # expression row (co-expression)
                c = vid2col.get(int(gg[t]))
                if c is not None:
                    Mexp[b0 + r_, c] = valA[ci, t]
            tf_pos = [(p, vid2tfrow[int(gg[p])]) for p in range(nb) if int(gg[p]) in vid2tfrow]
            g_pos = [(p, vid2col[int(gg[p])]) for p in range(nb) if int(gg[p]) in vid2col]
            if not tf_pos or not g_pos:
                continue
            tp = np.array([p for p, _ in tf_pos]); tr = np.array([r for _, r in tf_pos])
            gp = np.array([p for p, _ in g_pos]); gc = np.array([c for _, c in g_pos])
            rr, cc = np.meshgrid(tr, gc, indexing="ij")
            kr = int(lab_rand[b0 + r_])
            np.add.at(CNT, (kk, rr.ravel(), cc.ravel()), 1.0)
            np.add.at(CNT_R, (kr, rr.ravel(), cc.ravel()), 1.0)
            for L_ in range(NL):
                sub = attns[L_][r_][np.ix_(tp, gp)]
                np.add.at(ATT[L_], (kk, rr.ravel(), cc.ravel()), sub.ravel())
                np.add.at(ATT_R[L_], (kr, rr.ravel(), cc.ravel()), sub.ravel())
        if b0 % 200 == 0:
            print(f"[cssi] {b0}/{Nc} cells", flush=True)

    # ---- global co-expression on TF rows (the FIXED evaluation ruler) ----
    Mc = (Mexp - Mexp.mean(0)) / (Mexp.std(0) + 1e-8)
    tf_cols = np.array([gene_cols.get(tf, -1) for tf in tf_names])
    COEX = np.zeros((n_tf, G), np.float32)
    for r in range(n_tf):
        c = tf_cols[r]
        COEX[r] = (Mc[:, c] @ Mc) / Nc if c >= 0 else 0.0
    # TFs not in the target pool have no expression column -> drop them from scoring
    keep_tf = [tf for tf in tf_names if tf_cols[tf_row[tf]] >= 0]
    print(f"[cssi] scoring {len(keep_tf)} TFs with expression columns", flush=True)

    rng = np.random.default_rng(0)
    res = {"n_cells": int(Nc), "K": int(K), "strata_sizes": sizes.tolist(), "cluster": how, "layers": {}}
    METHODS = ("pooled", "cssi_max", "cssi_mean", "rand_max", "rand_mean")
    agg = {m: {"raw": [], "matched": [], "topk_f1": []} for m in METHODS}
    for L_ in range(NL):
        Sk = ATT[L_] / np.maximum(CNT, 1.0)                      # (K,n_tf,G) per-stratum mean attention
        vk = CNT >= MIN_CO
        # pooled = what our previous analysis did (sum over all cells, ignoring state)
        S_pool = ATT[L_].sum(0) / np.maximum(CNT.sum(0), 1.0); v_pool = CNT.sum(0) >= MIN_CO
        Sm = np.where(vk, Sk, -np.inf); S_max = Sm.max(0); v_any = vk.any(0)
        S_mean = np.where(vk, Sk, 0.0).sum(0) / np.maximum(vk.sum(0), 1)
        # random-strata control (same K, same sizes, no cell-state structure)
        SkR = ATT_R[L_] / np.maximum(CNT_R, 1.0); vkR = CNT_R >= MIN_CO
        S_maxR = np.where(vkR, SkR, -np.inf).max(0); v_anyR = vkR.any(0)
        S_meanR = np.where(vkR, SkR, 0.0).sum(0) / np.maximum(vkR.sum(0), 1)
        rec = {}
        for name, S, v in (("pooled", S_pool, v_pool), ("cssi_max", S_max, v_any), ("cssi_mean", S_mean, v_any),
                           ("rand_max", S_maxR, v_anyR), ("rand_mean", S_meanR, v_anyR)):
            r_ = score_matrix(S, v, keep_tf, tf_row, gene_cols, tf2t, COEX, rng)
            rec[name] = r_
            for m in ("raw", "matched", "topk_f1"):
                if not np.isnan(r_[m]):
                    agg[name][m].append(r_[m])
        res["layers"][L_] = rec
        print(f"[cssi] L{L_}: pooled m={rec['pooled']['matched']:.3f} | CSSI-max m={rec['cssi_max']['matched']:.3f} "
              f"| rand-max m={rec['rand_max']['matched']:.3f} | CSSI-mean m={rec['cssi_mean']['matched']:.3f} "
              f"| rand-mean m={rec['rand_mean']['matched']:.3f}", flush=True)

    print("\n[cssi] ===== MEAN ACROSS LAYERS =====", flush=True)
    res["summary"] = {}
    for m in METHODS:
        s = {k: float(np.mean(v)) for k, v in agg[m].items() if v}
        res["summary"][m] = s
        print(f"[cssi] {m:10s} raw={s.get('raw',float('nan')):.4f}  matched={s.get('matched',float('nan')):.4f}"
              f"  topK-F1={s.get('topk_f1',float('nan')):.4f}", flush=True)
    p, mx, rx = res["summary"]["pooled"], res["summary"]["cssi_max"], res["summary"]["rand_max"]
    mn, rn = res["summary"]["cssi_mean"], res["summary"]["rand_mean"]
    print(f"\n[cssi] CSSI-max vs pooled:      raw {mx['raw']-p['raw']:+.4f}  matched {mx['matched']-p['matched']:+.4f}"
          f"  topK-F1 x{mx['topk_f1']/max(p['topk_f1'],1e-9):.2f}", flush=True)
    print(f"[cssi] RANDOM-max vs pooled:     raw {rx['raw']-p['raw']:+.4f}  matched {rx['matched']-p['matched']:+.4f}"
          f"  topK-F1 x{rx['topk_f1']/max(p['topk_f1'],1e-9):.2f}   <- selection artifact baseline", flush=True)
    print(f"[cssi] REAL GAIN (CSSI - random): raw {mx['raw']-rx['raw']:+.4f}  matched {mx['matched']-rx['matched']:+.4f}"
          f"   | mean-variant: matched {mn['matched']-rn['matched']:+.4f}", flush=True)
    print(f"[cssi] (their reported topK gain: up to 1.85x)", flush=True)
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"[cssi] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
