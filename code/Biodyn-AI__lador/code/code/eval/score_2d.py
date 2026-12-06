"""Offline re-scoring of unified_grn.py's npz dumps under BOTH nulls.

  1-D = co-expression-matched negatives (what unified_grn.py itself reports)
  2-D = co-expression AND log-occurrence matched  (the strict null)

Matching happens at SCORING time, not forward-pass time, so this needs no GPU and no model: give it
the setup json + the npz files a run produced and it re-scores everything. That is why the pod pass
only ever has to run 1-D — the strict null is recovered here for free.

WHY 2-D. Matching on co-expression alone leaves detection rate uncontrolled. True TF-targets are
~1.26x more frequently observed and ~1.59 expression-bins higher than their co-expression-matched
negatives; scored ALONE on those sets, occurrence count reaches AUROC ~0.550 — beating most of the
model probes being reported. Gates after 2-D matching: co-expression 0.506, occurrence 0.506,
expression bin 0.521, within-cell rank 0.480.

Everything (pool, TF list, ground truth, validity mask, COEX) is taken FROM the run's own artifacts,
so this can never silently score one run's matrices against another run's gene pool.

  python score_2d.py --setup fixed_all.json --npz-glob "fixed_all__*.npz" --cache eval.pt \
                     --vocab vocab.json --out fixed_all_2d.json
"""
import os, sys, json, glob, argparse
from collections import defaultdict
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402  single source of truth for the matcher

# 200 permutations leaves the null's sd estimate loose enough that z wobbles by ~±0.45 between runs
# (measured: scGPT cosine_full z=+4.28 vs +3.82 on identical matrices; AUROC reproduced to 2e-4).
# That is harmless for a z=+4 result and decisive for a z=+2.0 one, and GPL's FFN sits exactly there,
# so borderline "z>2" calls need a tighter null.
N_PERM = 500


def auroc(sp, sn):
    d = sp[:, None] - sn[None, :]
    return (np.sum(d > 0) + 0.5 * np.sum(d == 0)) / (len(sp) * len(sn))


def build_sets(COEX, valid, tf2t_by_row, T, P, abund):
    """Matched sets depend only on (COEX, valid, abund) — NOT on the probe. Build once, reuse."""
    sets = []
    for r in range(T):
        cols = set(tf2t_by_row.get(r, []))
        pos = [j for j in cols if valid[r, j]]
        neg = [j for j in range(P) if j not in cols and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg,
                           None if abund is None else abund[pos],
                           None if abund is None else abund[neg])
        if len(pr) < 3:
            continue
        sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    return sets


def score(S, sets, rng):
    per = []
    for r, pp, nn in sets:
        s = np.r_[S[r, pp], S[r, nn]]
        if not np.all(np.isfinite(s)):
            continue
        per.append((s, len(pp)))
    if not per:
        return None
    obs = float(np.mean([auroc(s[:n], s[n:]) for s, n in per]))
    nul = np.empty(N_PERM)
    for i in range(N_PERM):
        nul[i] = np.mean([(lambda q: auroc(q[:n], q[n:]))(rng.permutation(s)) for s, n in per])
    return dict(auroc=obs, z=float((obs - nul.mean()) / (nul.std() + 1e-9)), n_tf=len(per),
                null_mean=float(nul.mean()), null_sd=float(nul.std()))


def layer_excess(per_layer, n_sim=20000):
    """DEPTH-FAIR summary of a layered probe: excess = best_layer − E[best of N under the null].

    A raw best-layer AUROC is a max over N draws, so a 24-layer model gets twice the chances of a
    12-layer one and looks better for nothing. Measured on 2-D-matched attention: ours314M best 0.5919
    vs scGPT 0.5503 suggests a big gap, but E[best of 24]=0.5291 and E[best of 12]=0.5247, so the
    honest margin is +0.0628 vs +0.0256.
    NOTE the across-layer mean is NOT a safe fallback — it assumes signal is uniform over depth, which
    is false (ours314M: layers 9-13 z=+4.1…+6.2, layers 3-8 significantly NEGATIVE to z=−2.6). It
    gives 0.5415 and would REVERSE the ranking vs scGPT. Use it only for probe combination.
    """
    a = np.array([p["auroc"] for p in per_layer])
    z = np.array([p["z"] for p in per_layer])
    sd = float(np.mean([p.get("null_sd", 0.0) for p in per_layer])) or 0.02
    mu = float(np.mean([p.get("null_mean", 0.5) for p in per_layer]))
    rng = np.random.default_rng(0)
    null_max = float(np.mean(rng.normal(mu, sd, (n_sim, len(a))).max(1)))
    bi = int(np.argmax(a))
    return dict(best_layer=bi, best=float(a[bi]), z_at_best=float(z[bi]),
                null_max_expected=null_max, excess=float(a[bi] - null_max),
                n_layers=len(a), layers_z_gt2=int((z > 2).sum()),
                mean_all=float(a.mean()),
                mean_significant=float(a[z > 2].mean()) if (z > 2).any() else float("nan"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--setup", required=True); ap.add_argument("--npz-glob", required=True)
    ap.add_argument("--cache", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--cells", type=int, default=600)
    ap.add_argument("--out", default="scored_2d.json")
    args = ap.parse_args()

    setup = json.load(open(args.setup))["setup"]
    pool_syms, tf_syms = setup["pool_syms"], setup["tf_syms"]
    tf2t_cols = setup["tf2t_cols"]
    tf2t_by_row = {i: tf2t_cols[s] for i, s in enumerate(tf_syms) if s in tf2t_cols}
    vocab = json.load(open(args.vocab))

    # abundance per POOL gene, from the run's own eval cells and the run's own pool order
    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    idx = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(SEED))[:Nc]
    gidA = data["gid"][idx].numpy(); nA = data["n"][idx].numpy()
    occ = defaultdict(int)
    for i in range(Nc):
        for t in range(int(nA[i])):
            occ[int(gidA[i, t])] += 1
    ABUND = np.log1p(np.array([occ.get(vocab[g], 0) for g in pool_syms], float))

    out = {}
    for f in sorted(glob.glob(args.npz_glob)):
        label = os.path.basename(f).split("__")[1].replace(".npz", "")
        d = np.load(f)
        valid, COEX = d["valid"], d["coex"]
        T, P = valid.shape
        if P != len(pool_syms) or T != len(tf_syms):
            print(f"[2d] SKIP {label}: npz is {T}x{P} but setup is "
                  f"{len(tf_syms)}x{len(pool_syms)} — different run, refusing to mix", flush=True)
            continue
        full = np.ones((T, P), bool)
        S1 = build_sets(COEX, valid, tf2t_by_row, T, P, None)
        S2 = build_sets(COEX, valid, tf2t_by_row, T, P, ABUND)
        F1 = build_sets(COEX, full, tf2t_by_row, T, P, None)
        F2 = build_sets(COEX, full, tf2t_by_row, T, P, ABUND)
        rec = {"gates": {}, "probes": {}}
        rng = np.random.default_rng(SEED)
        # gates: every confounder scored against its own matched negatives; all must be ~0.5
        for gname, G in (("coexpression", COEX), ("abundance", np.tile(ABUND, (T, 1)))):
            rec["gates"][gname] = {"1d": score(G, S1, rng), "2d": score(G, S2, rng)}
        for probe in ("cosine", "attention", "ffn"):
            if probe not in d:
                continue
            A = d[probe]
            if A.ndim == 2:
                rec["probes"][f"{probe}_full"] = {"1d": score(A, F1, rng), "2d": score(A, F2, rng)}
                rec["probes"][f"{probe}_cnt3"] = {"1d": score(A, S1, rng), "2d": score(A, S2, rng)}
            else:
                for tag, sets in (("1d", S1), ("2d", S2)):
                    per = [score(A[i], sets, rng) for i in range(A.shape[0])]
                    summ = layer_excess(per)          # EXCESS is the headline, not raw best-layer
                    summ["per_layer"] = [dict(auroc=p["auroc"], z=p["z"]) for p in per]
                    summ["auroc"] = summ["best"]; summ["z"] = summ["z_at_best"]
                    rec["probes"].setdefault(probe, {})[tag] = summ
        out[label] = rec
        g1 = rec["gates"]["abundance"]["1d"]; g2 = rec["gates"]["abundance"]["2d"]
        c2 = rec["gates"]["coexpression"]["2d"]
        print(f"\n=== {label} ===", flush=True)
        print(f"  gates 2-D: coexpression {c2['auroc']:.4f} (z={c2['z']:+.2f})  "
              f"abundance {g2['auroc']:.4f} (z={g2['z']:+.2f})   [1-D abundance was "
              f"{g1['auroc']:.4f} z={g1['z']:+.2f}]", flush=True)
        for k, v in rec["probes"].items():
            if "excess" in v.get("2d", {}):
                a, b = v["1d"], v["2d"]
                # EXCESS first — it is the only cross-model-comparable number for a layered probe.
                print(f"  {k:12s} 2-D EXCESS {b['excess']:+.4f}  "
                      f"(best {b['best']:.4f} L{b['best_layer']} z={b['z_at_best']:+.2f} "
                      f"vs E[best of {b['n_layers']}]={b['null_max_expected']:.4f}; "
                      f"{b['layers_z_gt2']}/{b['n_layers']} layers z>2)   [1-D excess {a['excess']:+.4f}]",
                      flush=True)
            elif v.get("2d"):
                a, b = v["1d"], v["2d"]   # unlayered probe: no selection, quote it directly
                print(f"  {k:12s} 2-D {b['auroc']:.4f} (z={b['z']:+5.2f}) [no layer selection]"
                      f"   [1-D {a['auroc']:.4f} z={a['z']:+5.2f}]", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\n[2d] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
