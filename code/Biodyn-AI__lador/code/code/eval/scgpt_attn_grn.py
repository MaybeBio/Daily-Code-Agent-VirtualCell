"""Strongest-vs-strongest: run the EXACT same attention-GRN probe on REAL scGPT that attn_grn.py runs on our
model. This gives scGPT's *best-extractable* attention regulatory signal (matched null, TF->target, best layer)
so we compare like-for-like -- not our best-probe (0.55) vs scGPT's COSINE (0.545), but our best vs scGPT's best.

Run with the local scgpt env:
  ~/anaconda3/envs/bio_mech_interp/bin/python scgpt_attn_grn.py --cells 500
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from attn_grn import mean_per_tf, EXCLUDE_TFS, MIN_CO, MATCH_WIN  # reuse identical scoring
MECH = "/Volumes/Crucial X6/MacBook/biomechinterp/biodyn-work/single_cell_mechinterp"
sys.path.insert(0, os.path.join(MECH, "external/scGPT"))
CKPT = os.path.join(MECH, "external/scGPT_checkpoints/whole-human")
N_BINS = 51


def build_scgpt(vocab, dev):
    from scgpt.model.model import TransformerModel
    m = TransformerModel(ntoken=len(vocab), d_model=512, nhead=8, d_hid=512, nlayers=12, vocab=vocab,
                         dropout=0.2, pad_token="<pad>", pad_value=-2.0, input_emb_style="continuous",
                         use_fast_transformer=False, do_mvc=False, do_dab=False, use_batch_labels=False,
                         cell_emb_style="avg-pool", n_cls=1)
    ck = torch.load(os.path.join(CKPT, "best_model.pt"), map_location="cpu")
    sd = {k.replace("Wqkv.", "in_proj_"): v for k, v in ck.items()}
    miss, unexp = m.load_state_dict(sd, strict=False)
    print(f"[scgpt-attn] loaded: {len(miss)} missing / {len(unexp)} unexpected", flush=True)
    m.transformer_encoder.enable_nested_tensor = False
    m.transformer_encoder.use_nested_tensor = False
    return m.to(dev).eval()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vocab", default=os.path.join(HERE, "vocab.json"))
    ap.add_argument("--enets2", default=os.path.join(HERE, "enets2_edges.tsv"))
    ap.add_argument("--cache", default="/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/"
                                       "codebase/route_a/scgpt/ckpt/scratch_data_512_120000.pt")
    ap.add_argument("--cells", type=int, default=500)
    ap.add_argument("--out", default=os.path.join(HERE, "results_1M", "attn_grn_scgpt.json"))
    args = ap.parse_args()
    dev = "cpu"
    torch.backends.mha.set_fastpath_enabled(False)   # force Python MHA path so attention capture runs
    vocab = json.load(open(args.vocab))
    model = build_scgpt(vocab, dev)
    NL = 12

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
    print(f"[scgpt-attn] {len(tf2t)} seq-TFs, {len(univ)} univ, {G} genes", flush=True)

    # capture per-layer attention via monkeypatch (force need_weights, per-head)
    store = {}

    def make_wrap(orig, li):
        def wrapped(q, k, v, **kw):
            kw["need_weights"] = True; kw["average_attn_weights"] = False
            out, w = orig(q, k, v, **kw)
            store[li] = w.detach()               # (B,H,L,L)
            return out, w
        return wrapped
    for li, layer in enumerate(model.transformer_encoder.layers):
        layer.self_attn.forward = make_wrap(layer.self_attn.forward, li)

    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    perm = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(0))[:Nc]
    ATT = [np.zeros((G, G), np.float64) for _ in range(NL)]; CNT = np.zeros((G, G), np.float64)
    Mexp = np.zeros((Nc, G), np.float32)
    B = 8
    with torch.no_grad():
        for bi in range(0, Nc, B):
            idx = perm[bi:bi + B]
            gid = data["gid"][idx].long().to(dev); val = data["val"][idx].float().to(dev); n = data["n"][idx].to(dev)
            L = gid.shape[1]; pad = torch.arange(L, device=dev)[None, :] >= n[:, None]
            _ = model._encode(src=gid, values=val, src_key_padding_mask=pad)
            attns = [store[li].mean(1).cpu().numpy() for li in range(NL)]   # mean over heads -> (B,L,L)
            gidc = gid.cpu().numpy(); valc = val.cpu().numpy(); nc = n.cpu().numpy()
            for bb in range(len(idx)):
                k = int(nc[bb]); gg = gidc[bb, :k]
                pos = [p for p in range(k) if int(gg[p]) in id2gi]
                if len(pos) < 2:
                    continue
                gi_idx = np.array([id2gi[int(gg[p])] for p in pos]); posa = np.array(pos)
                for p, j in zip(pos, gi_idx):
                    Mexp[bi + bb, j] = valc[bb, p]
                rr, cc = np.meshgrid(gi_idx, gi_idx, indexing="ij")
                for L_ in range(NL):
                    np.add.at(ATT[L_], (rr.ravel(), cc.ravel()), attns[L_][bb][np.ix_(posa, posa)].ravel())
                np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
            if bi % 80 == 0:
                print(f"[scgpt-attn] {bi}/{Nc}", flush=True)

    Mc = (Mexp - Mexp.mean(0)) / (Mexp.std(0) + 1e-8); COEX = (Mc.T @ Mc) / Nc
    cocount = np.maximum(CNT, 1.0)

    def score_dir(Smat):
        def fn(tf, pool):
            ti_ = id2gi[vocab[tf]]; cols = [id2gi[vocab[g]] for g in pool]
            return Smat[ti_, cols], CNT[ti_, cols] >= MIN_CO
        return fn

    out = {"n_cells": int(Nc), "layers": {}}; best = None
    print("\n[scgpt-attn] === per layer (raw), directions ===", flush=True)
    for L_ in range(NL):
        S = ATT[L_] / cocount; Ssym = 0.5 * (S + S.T); rec = {}
        for dn, Sm in [("fwd", S), ("rev", S.T), ("sym", Ssym)]:
            raw, ntf = mean_per_tf(score_dir(Sm), tf2t, [g for g in univ if g in vocab])
            rec[dn] = dict(raw=raw, n_tf=ntf)
        out["layers"][L_] = rec
        braw = max(rec.values(), key=lambda r: (r["raw"] if not np.isnan(r["raw"]) else 0))["raw"]
        print(f"[scgpt-attn] L{L_}: fwd={rec['fwd']['raw']:.3f} rev={rec['rev']['raw']:.3f} sym={rec['sym']['raw']:.3f}", flush=True)
        if best is None or (not np.isnan(braw) and braw > best[1]):
            best = (L_, braw)

    # PER-LAYER matched (fwd) + mean-across-layers with permutation null -- IDENTICAL to attn_grn.py
    rng = np.random.default_rng(0); poolset = set(univ); tf_sets = []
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
    N_PERM = 500; null = np.empty(N_PERM)
    for pi in range(N_PERM):
        pl = [rng.permutation(y) for y in base_labels]
        null[pi] = np.mean([layer_matched(Smats[L], pl) for L in range(NL)])
    p = float((np.sum(null >= mean_matched) + 1) / (N_PERM + 1))
    z = (mean_matched - null.mean()) / (null.std() + 1e-9)
    print(f"\n[scgpt-attn] per-layer matched (fwd): " + " ".join(f"{v:.3f}" for v in per_layer), flush=True)
    print(f"[scgpt-attn] MEAN-across-layers matched (fwd) = {mean_matched:.4f} (n_tf={len(tf_sets)}, "
          f"null {null.mean():.3f}+-{null.std():.3f}, z={z:.2f}, p={p:.3f})", flush=True)
    out["per_layer_matched_fwd"] = per_layer
    out["mean_matched_fwd"] = dict(mean=mean_matched, null_mean=float(null.mean()),
                                   null_sd=float(null.std()), z=float(z), p=p, n_tf=len(tf_sets))
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"[scgpt-attn] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
