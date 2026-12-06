"""Score a trained checkpoint on ENETS2 GRN, raw Figure-1 protocol (the literature-comparable axis):
  - cosine-raw on the static gene embedding  (directly vs GPL-2B 0.573 / scGPT 0.545 / co-exp 0.549)
  - FFN-interaction raw on contextual reps    (our model as an edge-ranker; best layer)
Self-contained: needs only torch/numpy/sklearn + vocab.json + enets2_edges.tsv + a cell cache for reps.

Usage:
  python scale_score.py --ckpt ckpt/scratch_bilinear_1M.pt --vocab vocab.json \
      --enets2 enets2_edges.tsv --cache cache_1M.pt --n-rep-cells 600
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

EXCLUDE_TFS = {"CTCF", "RAD21", "SMC3", "POLR2A", "TBP", "TAF1", "TAF7", "EP300", "CREBBP", "BRD4",
               "HDAC1", "HDAC2", "HDAC6", "SIRT6", "KDM1A", "EZH2", "SUZ12", "PHF8", "RCOR1",
               "SIN3A", "SIN3B", "CHD1", "CHD2"}


def load_model(ckpt_path, V, dev):
    ck = torch.load(ckpt_path, map_location="cpu")
    c = ck["config"]
    m = ScratchSCGPT(V, c.get("kind", "bilinear"), c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}  # torch.compile prefixes keys
    m.load_state_dict(sd); m.to(dev).eval()
    return m, ck


def enets2_tf2t(path, vocab):
    import csv
    tf2t = defaultdict(set)
    with open(path) as f:
        rd = csv.reader(f, delimiter="\t"); header = next(rd)
        ti, gi = header.index("tf"), header.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in vocab and b in vocab and a not in EXCLUDE_TFS and vocab[a] != vocab[b]:
                tf2t[a].add(b)
    return tf2t


def mean_tf_auroc(score_of_tf, tf2t, pool_syms):
    poolset = set(pool_syms); aurocs = []
    for tf, tgts in tf2t.items():
        pos = tgts & poolset
        if len(pos) < 3 or len(pool_syms) - len(pos) < 3:
            continue
        s = score_of_tf(tf, pool_syms)
        if s is None:
            continue
        labels = np.array([1 if g in pos else 0 for g in pool_syms])
        aurocs.append(roc_auc_score(labels, s))
    return (float(np.mean(aurocs)), len(aurocs)) if aurocs else (float("nan"), 0)


@torch.no_grad()
def ffn_input_reps(model, data, idx, dev, min_occ=10):
    """mean FFN-input (post-norm1) per gene per layer, unit-normed. Faithful to 33_scratch_eval.ffn_inputs."""
    NL = len(model.blocks)
    sums = {L: {} for L in range(NL)}; cnt = defaultdict(int)
    for b in range(0, len(idx), 8):
        ii = idx[b:b + 8]
        gid = data["gid"][ii].long().to(dev)
        val = data["val"][ii].to(dev); nn_ = data["n"][ii].to(dev)
        L = gid.shape[1]; ar = torch.arange(L, device=dev)[None, :]
        pad = ar >= nn_[:, None]
        vbin = val.clamp(0, N_BINS - 1).long()
        vbin = torch.where(pad, torch.full_like(vbin, N_BINS + 1), vbin)
        x = model.gene_emb(gid) + model.val_emb(vbin)
        for li, blk in enumerate(model.blocks):
            x1 = blk.norm1(x + blk.attn(x, pad))
            v = (~pad)
            xi = x1[v].float().cpu(); gi_ = gid[v].cpu().numpy()
            for t in range(xi.shape[0]):
                gg = int(gi_[t])
                sums[li][gg] = xi[t].clone() if gg not in sums[li] else sums[li][gg] + xi[t]
                if li == 0:
                    cnt[gg] += 1
            x = blk.norm2(x1 + blk.ffn(x1))
    keep = {g for g, c in cnt.items() if c >= min_occ}
    reps = {}
    for L in range(NL):
        r = {g: sums[L][g] / cnt[g] for g in keep if g in sums[L]}
        reps[L] = {g: v / (v.norm() + 1e-8) for g, v in r.items()}
    return reps


def interaction(ffn, Xg, Xh):
    A = ffn.linear1a.weight.detach(); B = ffn.linear1b.weight.detach(); W2 = ffn.linear2.weight.detach()
    ag = Xg @ A.t(); bg = Xg @ B.t(); ah = Xh @ A.t(); bh = Xh @ B.t()
    return (0.5 * (ag * bh + ah * bg) @ W2.t()).norm(dim=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--enets2", required=True); ap.add_argument("--cache", required=True)
    ap.add_argument("--n-rep-cells", type=int, default=600); ap.add_argument("--out", default="score.json")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    vocab = json.load(open(args.vocab)); V = len(vocab)
    m, ck = load_model(args.ckpt, V, dev)
    tf2t = enets2_tf2t(args.enets2, vocab)
    univ = sorted({t for ts in tf2t.values() for t in ts})
    seq_tfs = {tf for tf in tf2t if tf not in EXCLUDE_TFS}
    print(f"[score] val_corr={ck.get('best_val_corr'):.3f}  ENETS2: {len(seq_tfs)} seq-TFs, {len(univ)} univ targets", flush=True)

    # --- cosine-raw on static embedding (universal-target pool = all univ syms in vocab) ---
    E = m.gene_emb.weight.detach().float().cpu().numpy()
    En = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
    univ_cos = [g for g in univ if g in vocab]

    def cos_of_tf(tf, pool):
        return En[[vocab[g] for g in pool]] @ En[vocab[tf]]
    cos_auc, n_cos = mean_tf_auroc(cos_of_tf, tf2t, univ_cos)
    print(f"[score] COSINE-raw (static emb): {cos_auc:.4f}  (n_tf={n_cos})  "
          f"[GPL-2B 0.573 | scGPT 0.545 | co-exp 0.549 | ESM2/chance 0.500]", flush=True)

    # --- FFN-interaction raw on contextual reps (best layer) ---
    data = torch.load(args.cache)
    N = data["gid"].shape[0]
    perm = torch.randperm(N, generator=torch.Generator().manual_seed(20260713))
    idx = perm[:min(args.n_rep_cells, N)]
    reps = ffn_input_reps(m, data, idx, dev)
    best = None; ffn_layers = {}
    for L in range(len(m.blocks)):
        rep = reps[L]; ffn = m.blocks[L].ffn.to("cpu")
        pool_ids = sorted({vocab[g] for g in univ if g in vocab} & set(rep))
        if len(pool_ids) < 10:
            continue
        id2sym = {vocab[g]: g for g in univ if g in vocab}
        pool_syms = [id2sym[i] for i in pool_ids]
        repmat = torch.stack([rep[i] for i in pool_ids])

        def ffn_of_tf(tf, pool):
            tid = vocab[tf]
            if tid not in rep:
                return None
            X1 = rep[tid].unsqueeze(0).expand(len(pool), -1)
            return interaction(ffn, X1, repmat).numpy()
        auc, n_tf = mean_tf_auroc(ffn_of_tf, tf2t, pool_syms)
        ffn_layers[L] = dict(auroc=auc, n_tf=n_tf, n_targets=len(pool_ids))
        print(f"[score]   FFN-raw L{L}: {auc:.4f} (n_tf={n_tf}, n_targets={len(pool_ids)})", flush=True)
        if not np.isnan(auc) and (best is None or auc > best[1]):
            best = (L, auc)
    print(f"[score] FFN-raw BEST: L{best[0]} = {best[1]:.4f}", flush=True)
    out = dict(val_corr=ck.get("best_val_corr"), n_cells=ck["config"].get("n_cells"),
               cosine_raw=cos_auc, n_tf_cos=n_cos, ffn_raw_best=best[1], ffn_best_layer=best[0],
               ffn_layers=ffn_layers)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"[score] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
