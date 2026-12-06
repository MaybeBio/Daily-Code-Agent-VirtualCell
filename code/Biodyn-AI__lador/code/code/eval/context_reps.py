"""IDEAS 4 and 5 — both from a single forward pass over the benchmark cells.

IDEA 5, CENTRED REPS. The probe L2-normalises each gene's mean contextual vector but never removes the
mean gene direction first. That direction is the most likely carrier of abundance — the exact confound
the 2-D matched null exists to control. Subtracting it costs one line, and it is computed at all 24
layers so the comparison to the baseline is depth-fair rather than a single cherry-picked layer.

IDEA 4, CONTEXT-STRATIFIED REPS. Reps are currently averaged over all 2,500 cells, which dilutes any
edge active in only one cell type. Per-cell was already tested and failed (too noisy). This is the
untested middle ground: average within each of the 15 annotated hematopoietic clusters, build the
interaction matrix separately in each context, then aggregate ELEMENTWISE across contexts.

  Elementwise aggregation looks at no labels, so max-over-contexts is NOT the best-of-N selection
  problem that best-of-N LAYERS is. Nothing needs a depth-fair correction here. A context contributes
  to (g,h) only if BOTH genes were seen in >= MIN_CT cells of that cluster.

Reps are accumulated only for the ~12k pool+TF genes rather than the full 60,697-token vocab, which is
what makes 15 contexts fit in memory on this machine.
"""
import os, sys, json, glob, math, argparse
import numpy as np, torch, h5py
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc  # noqa: E402
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

MIN_CT = 3


def build_sets(d, matsdir, tfs, pool):
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]; tf2t = json.loads(str(d["tf2t"]))
    valid = np.ones((T, P), bool)
    for f in sorted(glob.glob(os.path.join(matsdir, "*.npz"))):
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    sets = []
    for r in range(T):
        cols = set(tf2t.get(tfs[r], []))
        pos = [j for j in cols if valid[r, j]]
        neg = [j for j in range(P) if j not in cols and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    return sets


def score(S, sets):
    return float(np.mean([auroc(np.nan_to_num(S)[r, p], np.nan_to_num(S)[r, n]) for r, p, n in sets]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--ckpt", required=True)
    ap.add_argument("--vocab", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--h5ad", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--layer", type=int, default=9, help="benchmark FFN layer, for the context variant")
    ap.add_argument("--batch", type=int, default=8); ap.add_argument("--device", default=None)
    ap.add_argument("--reps-cache", default=None,
                    help="npz to load the accumulated reps from, or write them to. The forward pass is "
                         "~30 min and is identical for every downstream variant, so caching it makes "
                         "re-running any of the analyses nearly free.")
    args = ap.parse_args()
    dev = args.device or ("cuda" if torch.cuda.is_available() else "mps")

    scv = json.load(open(args.vocab)); V = len(scv)
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    sets = build_sets(d, args.mats, tfs, pool)
    print(f"[cx] {len(sets)} scorable TFs", flush=True)

    # gene subset: pool + TFs only (not the full vocab) -> 15 contexts fit in memory
    genes = list(dict.fromkeys(pool + tfs))
    gi = {g: i for i, g in enumerate(genes)}
    nG = len(genes)
    vid2sub = np.full(V, -1, np.int64)
    for g in genes:
        if g in scv:
            vid2sub[scv[g]] = gi[g]
    sub_p = torch.tensor([gi[g] for g in pool], device=dev)
    sub_t = torch.tensor([gi[g] for g in tfs], device=dev)

    # cluster label per sampled cell
    rows = d["cells"]
    with h5py.File(args.h5ad, "r") as f:
        cats = [x.decode() if isinstance(x, bytes) else str(x)
                for x in f["obs"]["__categories"]["clusters"][:]]
        clu = f["obs"]["clusters"][:][rows]
    nC = len(cats)
    print(f"[cx] {nC} contexts, sizes: "
          f"{dict(zip(cats, np.bincount(clu, minlength=nC).tolist()))}", flush=True)

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict({k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()})
    m.to(dev).eval(); del ck
    NL, dm = c["layers"], c["d"]

    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    gg = torch.from_numpy(o_gid.astype(np.int64))
    vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
    nn_ = torch.from_numpy(o_n.astype(np.int64))
    padm = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
    vv = torch.where(padm, torch.full_like(vv, N_BINS + 1), vv)
    sub_map = torch.from_numpy(vid2sub).to(dev)
    clu_t = torch.from_numpy(clu.astype(np.int64))

    cache = args.reps_cache
    if cache and os.path.exists(cache):
        print(f"[cx] loading cached reps from {cache}", flush=True)
        zc = np.load(cache)
        GSUM = [torch.from_numpy(zc["gsum"][i]) for i in range(NL)]
        GCNT = torch.from_numpy(zc["gcnt"]); CSUM = torch.from_numpy(zc["csum"])
        CCNT = torch.from_numpy(zc["ccnt"])
        skip_forward = True
    else:
        GSUM = [torch.zeros(nG, dm, device=dev) for _ in range(NL)]
        GCNT = torch.zeros(nG, device=dev)
        CSUM = torch.zeros(nC, nG, dm, device=dev)      # context reps at args.layer only
        CCNT = torch.zeros(nC, nG, device=dev)
        skip_forward = False
    with torch.no_grad():
      if not skip_forward:
        for b0 in range(0, len(gg), args.batch):
            sl = slice(b0, min(b0 + args.batch, len(gg)))
            gid = gg[sl].to(dev); vb = vv[sl].to(dev); pd_ = padm[sl].to(dev)
            cl = clu_t[sl].to(dev)
            x = m.gene_emb(gid) + m.val_emb(vb)
            sub = sub_map[gid]                                       # (B, L)
            keep = (~pd_) & (sub >= 0)
            flat_s = sub[keep]
            for Li, blk in enumerate(m.blocks):
                att = blk.attn; B, Ln, _ = x.shape
                q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
                s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
                s = s.masked_fill(pd_[:, None, None, :], 0.0)
                a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
                out = att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d))
                x1 = blk.norm1(x + out)
                GSUM[Li].index_add_(0, flat_s, x1[keep])
                if Li == args.layer:
                    cflat = cl[:, None].expand(-1, Ln)[keep]
                    idx = cflat * nG + flat_s
                    CSUM.view(nC * nG, dm).index_add_(0, idx, x1[keep])
                    CCNT.view(-1).index_add_(0, idx, torch.ones(len(idx), device=dev))
                x = blk.norm2(x1 + blk.ffn(x1))
            GCNT.index_add_(0, flat_s, torch.ones(len(flat_s), device=dev))
            if b0 % 400 == 0:
                print(f"    reps {b0}/{len(gg)}", flush=True)

    # Get the rep tables OFF the accelerator before the matrix phase. Holding 24 layers (1.2 GB) plus
    # 15 contexts (0.8 GB) resident WHILE allocating the (CH, P, dff) intermediate thrashes this box:
    # measured at ~7 min per layer that way. Paged in one table at a time it is back to ~1.5 min.
    if not skip_forward:
        GSUM = [g.cpu() for g in GSUM]; GCNT = GCNT.cpu()
        CSUM = CSUM.cpu(); CCNT = CCNT.cpu()
        if hasattr(torch, "mps"):
            torch.mps.empty_cache()
        if cache:
            np.savez(cache, gsum=np.stack([g.numpy() for g in GSUM]), gcnt=GCNT.numpy(),
                     csum=CSUM.numpy(), ccnt=CCNT.numpy())
            print(f"[cx] cached reps -> {cache}", flush=True)

    def ffn_mat(R_cpu, Li):
        """interaction-norm matrix from a (nG, d) CPU rep table, at layer Li"""
        R = R_cpu.to(dev)
        f = m.blocks[Li].ffn
        W1a, W1b, W2 = f.linear1a.weight, f.linear1b.weight, f.linear2.weight
        Xp = R[sub_p]; A_ = Xp @ W1a.t(); B_ = Xp @ W1b.t()
        M = np.zeros((T, P), np.float32)
        CH = 12                       # (CH, P, dff) is the peak allocation; 16 swapped on this box
        for t0 in range(0, T, CH):
            ti = sub_t[t0:t0 + CH]; Xg = R[ti]
            ag = Xg @ W1a.t(); bg = Xg @ W1b.t()
            inter = 0.5 * (ag[:, None, :] * B_[None] + A_[None] * bg[:, None, :])
            M[t0:t0 + CH] = (inter @ W2.t()).norm(dim=-1).float().cpu().numpy()
            del inter
        del R, Xp, A_, B_
        if hasattr(torch, "mps"):
            torch.mps.empty_cache()
        return M

    def unit(R):
        return R / (R.norm(dim=1, keepdim=True) + 1e-8)

    seen = GCNT > 0                                   # CPU
    sub_p_c, sub_t_c = sub_p.cpu(), sub_t.cpu()
    res = {}
    with torch.no_grad():
        # ---------- IDEA 5: centred vs uncentred, all 24 layers ----------
        # the RAW per-layer curve is already on disk (ffn314M.npz); recompute it only at the
        # benchmark layer, as a reproduction check that this forward pass matches the registered run.
        miss = (~seen[sub_p_c]).numpy()
        Mr = ffn_mat(unit(GSUM[args.layer] / GCNT.clamp(min=1).unsqueeze(1)), args.layer)
        Mr[:, miss] = 0.0
        raw_check = score(Mr, sets)
        print(f"    raw reproduction at L{args.layer}: {raw_check:.4f} (registered 0.6508)", flush=True)
        cen_by_layer = []
        for Li in range(NL):
            R = GSUM[Li] / GCNT.clamp(min=1).unsqueeze(1)
            Rc = unit(R - R[seen].mean(0, keepdim=True))
            Mc = ffn_mat(Rc, Li); Mc[:, miss] = 0.0
            cen_by_layer.append(score(Mc, sets))
            if Li == args.layer:
                np.savez_compressed(args.out.replace(".json", f"_centred_L{Li}.npz"), ffn=Mc)
            print(f"    layer {Li}: centred {cen_by_layer[-1]:.4f}", flush=True)
        res["idea5"] = dict(centred_by_layer=cen_by_layer, raw_check_at_layer=raw_check,
                            centred_best=max(cen_by_layer),
                            centred_best_layer=int(np.argmax(cen_by_layer)),
                            centred_mean=float(np.mean(cen_by_layer)))

        # ---------- IDEA 4: per-context matrices at the benchmark layer ----------
        Li = args.layer
        Mglobal = ffn_mat(unit(GSUM[Li] / GCNT.clamp(min=1).unsqueeze(1)), Li)
        Mglobal[:, miss] = 0.0
        mats, oks = [], []
        for ci in range(nC):
            cnt = CCNT[ci]
            if int((cnt >= MIN_CT).sum()) < 200:
                print(f"    context {cats[ci]}: too few genes, skipped", flush=True); continue
            Mc = ffn_mat(unit(CSUM[ci] / cnt.clamp(min=1).unsqueeze(1)), Li)
            okg = (cnt >= MIN_CT)
            ok = (okg[sub_t_c][:, None] & okg[sub_p_c][None, :]).numpy()
            Mc[~ok] = np.nan
            mats.append(Mc); oks.append(ok)
            print(f"    context {cats[ci]}: {score(np.nan_to_num(Mc), sets):.4f} "
                  f"({ok.mean()*100:.0f}% of pairs usable)", flush=True)
        Mstack = np.stack(mats)                                       # (nc, T, P) with NaNs
        agg = {}
        with np.errstate(all="ignore"):
            agg["context_max"] = np.nanmax(Mstack, 0)
            agg["context_mean"] = np.nanmean(Mstack, 0)
            srt = -np.sort(-np.nan_to_num(Mstack, nan=-np.inf), axis=0)
            agg["context_top3mean"] = np.where(np.isfinite(srt[:3]).all(0),
                                               srt[:3].mean(0), np.nan)
            agg["context_max_over_global"] = np.nanmax(Mstack, 0) - Mglobal
        res["idea4"] = {"global_same_layer": score(Mglobal, sets),
                        "n_contexts_used": len(mats)}
        for k, M in agg.items():
            M = np.where(np.isfinite(M), M, 0.0)
            res["idea4"][k] = score(M, sets)
            np.savez_compressed(args.out.replace(".json", f"_{k}.npz"), ffn=M)

    print("\n=== IDEA 5 · centring the reps ===")
    print(f"  raw reproduction at L{args.layer}: {res['idea5']['raw_check_at_layer']:.4f} "
          f"(registered 0.6508)")
    print(f"  centred best L{res['idea5']['centred_best_layer']} {res['idea5']['centred_best']:.4f} "
          f"| across-layer mean {res['idea5']['centred_mean']:.4f}")
    print("\n=== IDEA 4 · context-stratified reps ===")
    for k, v in res["idea4"].items():
        print(f"  {k:<26}{v if isinstance(v,int) else f'{v:.4f}'}")
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"\n[cx] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
