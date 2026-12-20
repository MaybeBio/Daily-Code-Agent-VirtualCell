# -*- coding: utf-8 -*-
r"""
run_cand_ko_oe_seeds.py

Repeats the candidate knockout and overexpression analysis with more NV-Rep modules,
to settle whether the three candidates whose predicted shift sits inside the
seed-to-seed scatter at five seeds have any effect at all.

Everything else is left exactly as the original cand_ko_oe.py had it, the same
propagation, the same 100 expression-matched null genes, the same readout. Only the
number of trained modules changes, and the first five seeds are the original ones so
the new run contains the old one.

Outputs go to new file names; the original cand_ko_oe.csv is left untouched.

  probe first, trains one module and times one readout, then stops
    python run_cand_ko_oe_seeds.py --probe

  the real run
    python run_cand_ko_oe_seeds.py 50

"""
import os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))   # repository root
os.environ.setdefault("NVREP_UPLOADS", os.path.join(ROOT, "data"))
os.environ.setdefault("NTHREADS", "4")
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

PROBE = "--probe" in sys.argv
N_SEEDS = 50
for a in sys.argv[1:]:
    if a.isdigit():
        N_SEEDS = int(a)

import numpy as np, pandas as pd, scipy.sparse as sp

print(f"uploads root : {os.environ['NVREP_UPLOADS']}")
print(f"nvrep package: {ROOT}")
print(f"torch threads: {os.environ['NTHREADS']}")
print("loading data and building the unperturbed state ...", flush=True)
t0 = time.time()
_argv = sys.argv
sys.argv = [sys.argv[0]]
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])
sys.argv = _argv
print(f"  ready in {time.time()-t0:.0f}s, {Ld.shape[0]} cells x {Ld.shape[1]} genes, "
      f"{len(tgt)} target cells", flush=True)

ORIGINAL = [42, 123, 456, 789, 1024]
rs = np.random.default_rng(20261209)
extra = []
while len(extra) < max(0, N_SEEDS - len(ORIGINAL)):
    s = int(rs.integers(1, 10**6))
    if s not in ORIGINAL and s not in extra:
        extra.append(s)
SEEDS_USED = (ORIGINAL + extra)[:N_SEEDS]

CANDS = [g.upper() for g in CFG["candidates"]]
N_NULL_G = 100
RESC = np.where(~is_sus)[0]
q90_res = np.quantile(Ld[RESC], 0.9, axis=0)

E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K)
E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)

def build(seeds):
    out = []
    for i, s in enumerate(seeds, 1):
        t = time.time()
        Z, f = train_module_fn(E1, E2, sub, all_idx, s)
        out.append(dict(Z=Z, f=f, axis=Z[~is_sus].mean(0) - Z[is_sus].mean(0)))
        if i == 1 or i % 10 == 0 or i == len(seeds):
            print(f"  module {i}/{len(seeds)} (seed {s}) in {time.time()-t:.1f}s", flush=True)
    return out

def shift(P, models):
    Eq = C.topk_embed(sp.csr_matrix(P), genes, G.GV, G.GIDX, k=K)
    out = []
    for m in models:
        Zq = m["f"](Eq); ax = m["axis"]
        out.append(((Zq - m["Z"][tgt]) @ ax) / (ax @ ax))
    return float(np.mean(out, 0).mean()), np.array([o.mean() for o in out])

def perturb_cells(j, target_value=None):
    P = Ld[tgt].copy()
    d = (-P[:, j]) if target_value is None else np.clip(target_value - P[:, j], 0, None)
    if not np.any(d):
        return None
    P[:, j] += d
    keep, beta = propagate(j)
    P[:, keep] = np.clip(P[:, keep] + d[:, None] * beta[None, :], 0, None)
    return P

if PROBE:
    print("\nprobe, one module and one readout")
    t = time.time(); m1 = build([ORIGINAL[0]]); t_train = time.time() - t
    Pp = perturb_cells(gi[FOCUS])
    t = time.time(); shift(Pp, m1); t_shift1 = time.time() - t
    n_calls = len(CANDS) * 2 * (1 + N_NULL_G)
    # a readout embeds once, which does not depend on the module count, then projects per module
    print(f"  training one module      {t_train:6.1f}s")
    print(f"  one readout, one module  {t_shift1:6.1f}s")
    for n in (5, 50):
        total = t_train*n + n_calls*(t_shift1 + t_shift1*0.05*(n-1))
        print(f"  estimated total at {n:2d} seeds: {total/60:6.1f} min "
              f"({n_calls} readouts)")
    print("\nThe per-module share of a readout is assumed small, since the embedding is\n"
          "computed once per readout and only the projection repeats. If the real run\n"
          "drifts far from this, stop it and tell me.")
    sys.exit(0)

print(f"\ntraining {len(SEEDS_USED)} modules", flush=True)
t = time.time(); models = build(SEEDS_USED)
print(f"  training done in {(time.time()-t)/60:.1f} min", flush=True)

mu = Ld[tgt].mean(0); det = (Ld[tgt] > 0).mean(0)
dec = pd.qcut(pd.Series(mu).rank(method="first"), 10, labels=False).values
qui = pd.qcut(pd.Series(det).rank(method="first"), 5, labels=False).values
rng = np.random.default_rng(7)

def pool(j):
    p = np.where((dec == dec[j]) & (qui == qui[j]) & (np.arange(len(mu)) != j))[0]
    if len(p) < N_NULL_G:
        allg = np.arange(len(mu)); allg = allg[allg != j]
        p = allg[np.argsort(np.abs(mu[allg] - mu[j]))[:200]]
    return p

rows, nulls = [], []
t_all = time.time()
for g in CANDS:
    j = gi[g]
    for mode, tv in [("KO", None), ("OE", q90_res[j])]:
        t = time.time()
        P = perturb_cells(j, tv)
        if P is None:
            rows.append(dict(gene=g, mode=mode, shift=0.0, seeds_pos=0, n_seeds=len(SEEDS_USED),
                             seed_sd=np.nan, null_pct=np.nan, n_null=0))
            continue
        sh, ss = shift(P, models)
        ns = []
        for jj in rng.choice(pool(j), N_NULL_G, replace=False):
            Pn = perturb_cells(int(jj), q90_res[int(jj)] if mode == "OE" else None)
            if Pn is None:
                continue
            ns.append(shift(Pn, models)[0])
        ns = np.array(ns)
        nulls += [dict(gene=g, mode=mode, shift=float(v)) for v in ns]
        se = float(np.std(ss, ddof=1) / np.sqrt(len(ss)))
        rows.append(dict(gene=g, mode=mode, shift=sh, seeds_pos=int((ss > 0).sum()),
                         n_seeds=len(ss), seed_sd=float(np.std(ss)), seed_se=se,
                         shift_over_se=(sh / se if se > 0 else np.nan),
                         null_pct=float((ns >= sh).mean()), n_null=len(ns)))
        print(f"  {g:9s} {mode}  shift {sh:+.5f}  seeds+ {int((ss>0).sum())}/{len(ss)}  "
              f"null_pct {float((ns>=sh).mean()):.3f}  [{(time.time()-t)/60:.1f} min]", flush=True)

out = os.path.join(HERE, f"cand_ko_oe_{len(SEEDS_USED)}seeds.csv")
pd.DataFrame(rows).to_csv(out, index=False)
pd.DataFrame(nulls).to_csv(os.path.join(HERE, f"cand_ko_oe_null_{len(SEEDS_USED)}seeds.csv"), index=False)
pd.DataFrame(dict(seed=SEEDS_USED)).to_csv(os.path.join(HERE, "seeds_used.csv"), index=False)
print(f"\ndone in {(time.time()-t_all)/60:.1f} min -> {os.path.basename(out)}")
