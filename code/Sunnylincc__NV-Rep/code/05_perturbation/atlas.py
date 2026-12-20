"""Perturbation atlas: genome-wide screens in both directions and in both cell groups, and a regulon-level screen.
Model, propagation (|r| >= 0.2, one step) and readout as perturb.py; the shift is the projection onto the
susceptible-to-resilient axis, so positive values always mean movement toward the resilient state.
Usage: python atlas.py <mode> [START STOP]
  ko_sus   knockout in susceptible cells (C28, C35, C36), per-subtype shifts        -> atlas_ko_sus_<start>.csv
  oe_sus   overexpression in susceptible cells to the 90th percentile of resilient cells -> atlas_oe_sus_<start>.csv
  ko_res   knockout in resilient cells (C22, C33, C43), per-subtype shifts          -> atlas_ko_res_<start>.csv
  regulon  activated targets of each CollecTRI TF halved in susceptible cells, against size-matched random sets
           -> atlas_regulon.csv, atlas_regulon_null.csv
Gene universe: genes detected in at least 5% of susceptible or of resilient cells (atlas_universe.txt)."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
MODE = sys.argv[1]; ARGS = sys.argv[2:]; sys.argv = [sys.argv[0]]
sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])
import numpy as np, pandas as pd, scipy.sparse as sp

SUSC = np.where(is_sus)[0]; RESC = np.where(~is_sus)[0]
det_s = (Ld[SUSC] > 0).mean(0); det_r = (Ld[RESC] > 0).mean(0)
UNI = np.where((det_s >= 0.05) | (det_r >= 0.05))[0]
if MODE == "ko_sus" and not ARGS: open(os.path.join(HERE, "atlas_universe.txt"), "w").write("\n".join(genes[UNI]))
q90_res = np.quantile(Ld[RESC], 0.9, axis=0)

E1 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K); E2 = C.topk_embed(L, genes, G.GV, G.GIDX, k=K, exclude=hk)
models = []
for s in SEEDS:
    Z, f = train_module_fn(E1, E2, sub, all_idx, s)
    models.append(dict(Z=Z, f=f, axis=Z[~is_sus].mean(0) - Z[is_sus].mean(0)))

def shift(P, cells):
    Eq = C.topk_embed(sp.csr_matrix(P), genes, G.GV, G.GIDX, k=K); out = []
    for m in models:
        Zq = m["f"](Eq); ax = m["axis"]; out.append(((Zq - m["Z"][cells]) @ ax) / (ax @ ax))
    return np.mean(out, 0), np.array([o.mean() for o in out])

def perturb(j, cells, target_value=None):
    P = Ld[cells].copy()
    d = (-P[:, j]) if target_value is None else np.clip(target_value - P[:, j], 0, None)
    if not np.any(d): return None
    P[:, j] += d
    keep, beta = propagate(j)
    P[:, keep] = np.clip(P[:, keep] + d[:, None] * beta[None, :], 0, None)
    return P

if MODE in ("ko_sus", "oe_sus", "ko_res"):
    cells = RESC if MODE == "ko_res" else SUSC
    subs = sorted(set(sub[cells]))
    a, b = (int(ARGS[0]), int(ARGS[1])) if ARGS else (0, len(UNI))
    rows, t0 = [], time.time()
    for n_, j in enumerate(UNI[a:b]):
        P = perturb(j, cells, q90_res[j] if MODE == "oe_sus" else None)
        r = dict(gene=genes[j])
        if P is None:
            r.update(shift=0.0, seeds_pos=0, n_changed=0)
        else:
            sh, ss = shift(P, cells)
            r.update(shift=float(sh.mean()), seeds_pos=int((ss > 0).sum()), n_changed=int((P[:, j] != Ld[cells, j]).sum()))
            for t in subs: r["shift_" + t.split("_")[0]] = float(sh[sub[cells] == t].mean())
        rows.append(r)
        if n_ % 250 == 0: print(MODE, a + n_, len(UNI), round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(HERE, f"atlas_{MODE}_{a}.csv"), index=False)

elif MODE == "regulon":
    CT = pd.read_csv(os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "data/collectri_mouse.csv"))
    gidx = {g: i for i, g in enumerate(genes)}
    CT["t"] = CT.target.str.upper().map(gidx)
    CT = CT[CT.t.notna() & (CT.weight > 0)]
    CT = CT[CT.t.astype(int).isin(set(UNI))]
    reg = {tf: np.unique(g.t.astype(int).values) for tf, g in CT.groupby("source")}
    reg = {tf: v for tf, v in reg.items() if 10 <= len(v) <= 500}
    def halve(js):
        P = Ld[SUSC].copy(); P[:, js] *= 0.5; return P
    rows = []
    for n_, (tf, js) in enumerate(reg.items()):
        sh, ss = shift(halve(js), SUSC)
        rows.append(dict(tf=tf, n_targets=len(js), shift=float(sh.mean()), seeds_pos=int((ss > 0).sum()),
                         **{"shift_" + t.split("_")[0]: float(sh[sub[SUSC] == t].mean()) for t in sorted(set(sub[SUSC]))}))
        if n_ % 50 == 0: print("regulon", n_, len(reg), flush=True)
    R = pd.DataFrame(rows)
    # size-matched null: random sets drawn from the universe, matched to each regulon's target expression profile
    mu_s = Ld[SUSC].mean(0); bins = pd.qcut(mu_s[UNI], 10, labels=False, duplicates="drop"); binof = dict(zip(UNI, bins))
    members = {k: UNI[bins == k] for k in np.unique(bins)}
    rng = np.random.default_rng(5); null = []
    sizes = np.unique(np.clip(np.round(np.geomspace(10, 500, 12)).astype(int), 10, 500))
    templates = {s: [js for js in reg.values() if abs(np.log(len(js) / s)) < 0.35] for s in sizes}
    for s in sizes:
        tpl = templates[s] or [list(reg.values())[0]]
        for b in range(60):
            js = tpl[rng.integers(len(tpl))]
            rj = np.unique([rng.choice(members[binof[j]]) for j in js])
            sh, _ = shift(halve(rj), SUSC); null.append(dict(size=len(rj), shift=float(sh.mean())))
        print("null size", s, flush=True)
    N = pd.DataFrame(null); N.to_csv(os.path.join(HERE, "atlas_regulon_null.csv"), index=False)
    lsz = np.log(N["size"].values)
    for i, r in R.iterrows():
        w = np.abs(lsz - np.log(r.n_targets)) < 0.5
        n = N["shift"].values[w] if w.sum() >= 30 else N["shift"].values[np.argsort(np.abs(lsz - np.log(r.n_targets)))[:60]]
        R.loc[i, "null_pct"] = float((n >= r["shift"]).mean()); R.loc[i, "z"] = float((r["shift"] - n.mean()) / (n.std() + 1e-9))
    R.sort_values("z", ascending=False).to_csv(os.path.join(HERE, "atlas_regulon.csv"), index=False)
