"""
SAE paper #12 -- the multi-tissue control. Is the low TF specificity the MODEL or the DATA?

THE PAPER'S VERSION. Train one SAE on K562 activations only, another on pooled K562 + Tabula
Sapiens, and re-run the perturbation-specificity test on both.
  K562-only L11    : 6.2% TF specificity (3 of 48 TFs)
  multi-tissue L11 : 10.4% (5 of 48)
  gains and losses are non-systematic (5 gained, 3 lost, 40 unchanged)
  TF feature representation actually DROPS, 64.5% -> 60.5%
  conclusion: the model, not the training data, is the bottleneck.

OUR VERSION, three arms instead of two. Our existing atlas was trained on IMMUNE cells while the
perturbation data (Adamson) is K562, so we can separate two things the paper cannot:

  arm A  k562_only    SAE trained on K562 control cells        <- the paper's single-tissue arm
  arm B  multitissue  SAE trained on K562 + immune + lung + pancreas, pooled
  arm C  immune_only  SAE trained on immune cells only         <- the WRONG tissue entirely

Arm C prices the tissue mismatch. If arm A beats arm C, matching the tissue matters. If arm B beats
arm A, diversity matters. If all three land together, it is the model.

CONTROLS, both of which the paper lacks:
  1. TRAINING POSITIONS ARE MATCHED across arms. Otherwise a multi-tissue arm trained on more data
     is a data-QUANTITY result dressed up as a data-DIVERSITY result.
  2. Every specificity number is paired with the same measurement for a RANDOMLY CHOSEN gene. With
     tens of responding features a "specific" hit arrives by chance; in stage D that control turned
     5.0% into an excess of 3.3 points.
Also kept from stage D: responders need FDR < 0.05 AND Cohen's d > 0.8. FDR alone flagged 818 of
4096 features.
"""
import argparse, json, os, sys, time
import numpy as np
import torch

sys.path.insert(0, "/workspace")
from sae_atlas import TopKSAE, train_sae, feature_top_genes  # noqa: E402
DEV = "cuda"


def log(*a):
    print(*a, flush=True)


@torch.no_grad()
def layer_acts(M, X, cols, ids, layer, n_cells, bs=16):
    """Flat (position, d) activations at `layer`, plus the gene id at each position."""
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    out = []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == layer:
                break
        out.append(h.half().cpu())
    H = torch.cat(out)
    real = ~pad
    return H[real.cpu()].float().numpy(), g[real].cpu().numpy()


@torch.no_grad()
def percell(sae, mu, M, X, cols, ids, layer, n_cells, bs=16):
    G, V, NN = M.tokenize(X[:n_cells], cols, ids, np.random.default_rng(0))
    g, v, pad = M._pack(G, V, NN)
    net = M.net
    out = []
    for i in range(0, g.shape[0], bs):
        h = net.gene_emb(g[i:i + bs]) + net.val_emb(v[i:i + bs])
        pd = pad[i:i + bs]
        for li, blk in enumerate(net.blocks, start=1):
            h = blk(h, pd)
            if li == layer:
                break
        B, P, d = h.shape
        code = sae.encode(h.reshape(B * P, d), mu).view(B, P, -1)
        m = (~pd).float().unsqueeze(-1)
        out.append(((code * m).sum(1) / m.sum(1).clamp(min=1)).float().cpu())
    return torch.cat(out).numpy()


def specificity(act_ctrl, act_by_target, feat_own, tf_set, rng, shared_syms,
                coh_gate=0.8, n_draw=200):
    """TF specificity with the random-gene control.

    FIX: the random gene is drawn from a SHARED symbol list passed in from outside, not from each
    arm's own vocabulary. Drawing per-arm made the control easier for a narrow-vocabulary arm
    (P(hit) ~ 50/|vocab|, so 15.4% against 6.4% between arms) -- larger than the effect being
    measured. And it is now averaged over 200 draws per target instead of one: a single draw over
    60 targets gives a standard error of about 4.6 points, which cannot resolve a 4-point effect.
    The target gene itself is excluded from the draw.
    """
    from scipy.stats import mannwhitneyu
    all_syms = list(shared_syms)
    n_any = n_spec = n_null = 0
    resp, spec, nullspec = [], [], []
    per_tf = {}
    for gname, act_p in act_by_target.items():
        pv = np.ones(act_p.shape[1])
        for f in range(act_p.shape[1]):
            a, c_ = act_p[:, f], act_ctrl[:, f]
            if a.std() < 1e-9 and c_.std() < 1e-9:
                continue
            try:
                pv[f] = mannwhitneyu(a, c_).pvalue
            except Exception:
                pass
        order = np.argsort(pv)
        q = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
        fdr = set(order[q < 0.05].tolist())
        pooled = np.sqrt((act_p.var(0) + act_ctrl.var(0)) / 2.0) + 1e-12
        coh = np.abs(act_p.mean(0) - act_ctrl.mean(0)) / pooled
        sig = [f for f in range(len(pv)) if f in fdr and coh[f] > coh_gate]
        resp.append(len(sig))
        hit = [f for f in sig if gname in feat_own[f]]
        spec.append(len(hit))
        pool = [x for x in all_syms if x != gname]
        draws = rng.choice(pool, n_draw, replace=True)
        cnts = [len([f for f in sig if d in feat_own[f]]) for d in draws]
        nullspec.append(float(np.mean(cnts)))
        n_null += float(np.mean([c > 0 for c in cnts]))
        n_any += int(len(sig) > 0); n_spec += int(len(hit) > 0)
        per_tf[gname] = int(len(hit) > 0)
    n = max(len(act_by_target), 1)
    tf_hits = sum(1 for k, v in per_tf.items() if k in tf_set and v)
    n_tf = sum(1 for k in per_tf if k in tf_set)
    return {"n_targets": len(act_by_target), "pct_any": 100.0 * n_any / n,
            "mean_responding": float(np.mean(resp)) if resp else 0.0,
            "pct_specific": 100.0 * n_spec / n,
            "pct_specific_random_gene": 100.0 * n_null / n,
            "mean_specific": float(np.mean(spec)) if spec else 0.0,
            "mean_specific_random_gene": float(np.mean(nullspec)) if nullspec else 0.0,
            "n_tf_targets": n_tf, "tf_hits": tf_hits,
            "pct_tf_specific": 100.0 * tf_hits / max(n_tf, 1),
            "per_target": per_tf}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layer", type=int, default=10)
    ap.add_argument("--positions", type=int, default=400000)
    ap.add_argument("--steps", type=int, default=3000)
    ap.add_argument("--targets", type=int, default=60)
    ap.add_argument("--out", default="/workspace/out/sae_multitissue.json")
    args = ap.parse_args()
    import anndata as ad
    import embedders as E
    from run_eval import load
    t0 = time.time()
    log("=" * 100)
    log("SAE #12 -- multi-tissue control: is the low specificity the model or the data?")
    log("=" * 100)
    M = E.Scratch(args.ckpt, "mt", layer=-1)
    d_model = M.net.gene_emb.weight.shape[1]

    # ---- K562 (Adamson) -----------------------------------------------------------------
    A = ad.read_h5ad("/workspace/data/adamson.h5ad")
    lab = A.obs["perturbation"].astype(str).values
    low = np.char.lower(lab.astype(str))
    ctrl = (np.char.find(low, "(mod)") >= 0) | (np.char.find(low, "gal4") >= 0)
    sym_a = np.array([str(s).upper() for s in A.var.index])
    cols_a, ids_a = M.gene_map(sym_a)
    id2sym_a = {int(i): str(sym_a[c]) for c, i in zip(cols_a, ids_a)}
    ctrl_rows = np.where(ctrl)[0]
    # FIX: the control cells used for MEASUREMENT were inside arms A and B's training data but not
    # arm C's, so two arms had a memorised control side and one did not. Three disjoint slices.
    n_c = len(ctrl_rows)
    ctrl_eval = ctrl_rows[:min(300, n_c // 4)]
    ctrl_name = ctrl_rows[len(ctrl_eval):len(ctrl_eval) + min(300, n_c // 4)]
    ctrl_train = ctrl_rows[len(ctrl_eval) + len(ctrl_name):]
    log("  Adamson: %d cells, %d control, %d perturbations"
        % (A.shape[0], ctrl.sum(), len(set(lab[~ctrl]))))

    tf_set = set()
    for line in open("/workspace/t141_data/trrust_human.tsv"):
        p = line.split("\t")
        if p:
            tf_set.add(p[0].upper())
    log("  TRRUST transcription factors: %d" % len(tf_set))

    pools = {}
    Ak, gk = layer_acts(M, A.X[ctrl_train], cols_a, ids_a, args.layer, 900)
    A_name, g_name = layer_acts(M, A.X[ctrl_name], cols_a, ids_a, args.layer, len(ctrl_name))
    pools["k562"] = (Ak, gk, id2sym_a)
    log("  K562 controls split disjointly: %d train / %d naming / %d eval"
        % (len(ctrl_train), len(ctrl_name), len(ctrl_eval)))
    log("  K562 control pool: %s positions" % format(len(Ak), ","))

    tis = []
    # pancreas.h5ad is EXCLUDED: its matrix is already normalised (integer-valued 0%, max 1.45e6)
    # while Adamson, immune and lung are raw counts (integer-valued 100%). Pooling a differently
    # scaled tissue would put a preprocessing difference inside the multi-tissue arm and it would
    # read as a diversity effect. heart_disease and lung_disease lack the columns the loader needs.
    for nm in ("immune", "lung"):
        X, y, b, var = load("/workspace/data/%s.h5ad" % nm, 700)
        c_, i_ = M.map_genes(var)
        a_, g_ = layer_acts(M, X, c_, i_, args.layer, 650)
        tis.append((a_, g_, {int(i): str(var[c]).upper() for c, i in zip(c_, i_)}))
        log("  %-9s pool: %s positions" % (nm, format(len(a_), ",")))

    imm = tis[0]
    id2sym_all = dict(id2sym_a)
    for t in tis:
        id2sym_all.update(t[2])

    # FIX: the first version concatenated K562 first and then truncated from the FRONT, so the
    # "multi-tissue" arm came out ~69% K562 and shared most of its rows with the K562-only arm.
    # That guarantees the two arms agree and would reproduce the paper's null by construction.
    # Build every arm by RANDOM subsample, with equal quotas per source in arm B, and assert it.
    def sub(a, g, n, seed):
        i = np.sort(np.random.default_rng(seed).choice(len(a), n, replace=False))
        return a[i], g[i]

    n_src = 1 + len(tis)
    n_match = min(args.positions, len(Ak), len(imm[0]), n_src * min(len(t[0]) for t in tis))
    q = n_match // n_src
    parts = [sub(Ak, gk, q, 1)] + [sub(t[0], t[1], q, 2 + j) for j, t in enumerate(tis)]
    multi_A = np.concatenate([p_[0] for p_ in parts])
    multi_g = np.concatenate([p_[1] for p_ in parts])
    assert len(multi_A) == n_src * q, "arm B composition broken"
    log("\n  training positions per arm, MATCHED: %s" % format(n_src * q, ","))
    log("  arm B composition (must be equal): %s" % [len(p_[0]) for p_ in parts])

    aA = sub(Ak, gk, n_src * q, 11)
    aC = sub(imm[0], imm[1], n_src * q, 12)
    arms = {
        "A_k562_only": (aA[0], aA[1], id2sym_a),
        "B_multitissue": (multi_A, multi_g, id2sym_all),
        "C_immune_only": (aC[0], aC[1], imm[2]),
    }

    # ---- per-target activations, computed once per arm ----------------------------------
    known = set(id2sym_a.values())
    all_t = [p for p in sorted(set(lab[~ctrl])) if (lab == p).sum() >= 30]
    targets = [p for p in all_t if p.split("_")[0].upper() in known][:args.targets]
    log("  perturbation targets: %d of %d (dropped %d whose gene is not in the model vocabulary)"
        % (len(targets), len(all_t), len(all_t) - len([p for p in all_t
                                                       if p.split("_")[0].upper() in known])))
    shared_syms = sorted(known)
    log("  shared symbol pool for the random-gene control: %d genes" % len(shared_syms))

    rep = {}
    for name, (Ap, gp, i2s) in arms.items():
        sae, mu, st = train_sae(Ap, 4 * d_model, k=32, steps=args.steps)
        # FIX: name features on ONE SHARED corpus of held-out K562 cells, not on each arm's own
        # training pool and vocabulary. Naming per-arm meant the immune arm could never name an
        # Adamson gene, so the arm ordering fell out of the naming step with no model involved.
        # The test is run on K562, so the naming must be on K562 too. Only the SAE weights differ.
        fg = feature_top_genes(sae, mu, A_name, g_name, id2sym_a, top_n=50)
        feat_own = [set(x.upper() for x in fg[f]) for f in range(len(fg))]
        tf_repr = 100.0 * np.mean([len(o & tf_set) > 0 for o in feat_own])
        act_ctrl = percell(sae, mu, M, A.X[ctrl_eval], cols_a, ids_a, args.layer, len(ctrl_eval))
        by_t = {}
        for p in targets:
            gname = p.split("_")[0].upper()
            rows = np.where(lab == p)[0][:150]
            by_t[gname] = percell(sae, mu, M, A.X[rows], cols_a, ids_a, args.layer, len(rows))
        r = specificity(act_ctrl, by_t, feat_own, tf_set, np.random.default_rng(0), shared_syms)
        r.update({"var_explained": float(st["var_explained"]), "dead_pct": float(st["dead_pct"]),
                  "tf_feature_representation_pct": float(tf_repr)})
        rep[name] = r
        log("\n  %s   VE %.1f%%  dead %.1f%%  TF-representing features %.1f%%"
            % (name, 100 * r["var_explained"], r["dead_pct"], tf_repr))
        log("    knockdowns moving >=1 feature   %.0f%%" % r["pct_any"])
        log("    mean responding features        %.1f" % r["mean_responding"])
        log("    TARGET-specific                 %.1f%%  (random gene %.1f%%)"
            % (r["pct_specific"], r["pct_specific_random_gene"]))
        log("    TF-specific (%d TRRUST TFs)      %.1f%%" % (r["n_tf_targets"], r["pct_tf_specific"]))
        del sae
        torch.cuda.empty_cache()

    log("\n" + "=" * 100)
    log("  %-16s %10s %14s %14s %16s" % ("arm", "TF-spec", "target-spec", "random-gene",
                                         "excess over random"))
    for k in ("A_k562_only", "B_multitissue", "C_immune_only"):
        r = rep[k]
        log("  %-16s %9.1f%% %13.1f%% %13.1f%% %15.1f pts"
            % (k, r["pct_tf_specific"], r["pct_specific"], r["pct_specific_random_gene"],
               r["pct_specific"] - r["pct_specific_random_gene"]))
    a, b_, c = rep["A_k562_only"], rep["B_multitissue"], rep["C_immune_only"]
    log("\n  paper: K562-only 6.2%% -> multi-tissue 10.4%%, a 4.2-point gain, and it concluded")
    log("  the MODEL is the bottleneck because the gain was small and non-systematic.")
    log("  ours:  K562-only %.1f%% -> multi-tissue %.1f%%, a %+.1f-point change"
        % (a["pct_tf_specific"], b_["pct_tf_specific"],
           b_["pct_tf_specific"] - a["pct_tf_specific"]))
    log("  tissue mismatch costs %+.1f points (K562-only minus immune-only)"
        % (a["pct_tf_specific"] - c["pct_tf_specific"]))
    rep["_comparison"] = {
        "k562_minus_immune": a["pct_tf_specific"] - c["pct_tf_specific"],
        "multi_minus_k562": b_["pct_tf_specific"] - a["pct_tf_specific"],
        "matched_positions": int(n_match)}
    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
