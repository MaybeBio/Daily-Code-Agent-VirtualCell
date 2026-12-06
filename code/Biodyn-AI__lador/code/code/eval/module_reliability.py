"""Is there a RESOLUTION at which the perturbation signal is reliable?

Single genes are hopeless on Replogle: two guide sets against the same gene agree at r = 0.0099, so a
perfect model tops out near 0.07. But a model does not have to predict single genes. If the response
of a PATHWAY or a co-expression MODULE is reproducible, that is a real target — and no current
benchmark operates there.

An earlier test binned ARBITRARY neighbouring genes and barely helped (0.005 -> 0.010). That is the
wrong kind of bin: averaging unrelated genes shrinks noise but also cancels signal. Genes in a real
module move TOGETHER, so their signal adds coherently while their noise averages down. This tests the
right version.

NO LEAKAGE. Modules are defined from Adamson's CONTROL cells. Those are K562 — the same cell type as
Replogle K562 — so the same modules apply to both datasets, and the definition never sees the
perturbation data whose reliability is being measured.

THE CONTROL THAT MAKES IT INTERPRETABLE. Random bins of the SAME SIZES are scored alongside. If
modules and random bins improve equally, all that happened is noise-averaging and the "modules" claim
is empty. Only an excess over matched random bins means modules concentrate signal.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402


def build_modules(h5ad_ctrl, n_mod, top_genes):
    """Cluster genes by co-expression in CONTROL cells only."""
    import scanpy as sc
    from sklearn.cluster import KMeans
    a = sc.read_h5ad(h5ad_ctrl)
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    cond = a.obs["condition"].astype(str).values
    lab = np.array([c.replace("+ctrl", "") for c in cond])
    X = a.X.tocsr()[lab == "ctrl"]
    var = a.var_names.astype(str).values
    gm = np.asarray(X.mean(0)).ravel()
    keep = np.argsort(-gm)[:top_genes]
    M = np.asarray(X[:, keep].todense(), np.float32)
    Mz = (M - M.mean(0)) / (M.std(0) + 1e-8)
    # Cluster genes on their correlation profile. Clustering 4,000 genes directly in 24,000-cell
    # space is far too slow, so project the CELL axis onto 60 principal components first. Correlations
    # between genes are preserved to the extent the PCs capture the variance, which is what matters
    # for grouping co-expressed genes.
    from sklearn.decomposition import PCA
    Y = PCA(n_components=min(60, Mz.shape[0] - 1), random_state=SEED).fit_transform(Mz.T)
    km = KMeans(n_clusters=n_mod, n_init=4, random_state=SEED).fit(Y)
    return {var[keep[i]]: int(km.labels_[i]) for i in range(len(keep))}


def reliability(A, B, groups, rng, n_rand_match=True):
    """A,B: two independent estimates of Delta (perts x genes). groups: array of module id per gene."""
    def collapse(Z, g):
        K = g.max() + 1
        out = np.zeros((Z.shape[0], K))
        for k in range(K):
            m = g == k
            if m.sum():
                out[:, k] = Z[:, m].mean(1)
        return out
    ga, gb = collapse(A, groups), collapse(B, groups)
    rs = [np.corrcoef(ga[i], gb[i])[0, 1] for i in range(len(ga))
          if ga[i].std() > 0 and gb[i].std() > 0]
    cm = 0.5 * (ga.mean(0) + gb.mean(0))
    rr = [np.corrcoef(ga[i] - cm, gb[i] - cm)[0, 1] for i in range(len(ga))
          if (ga[i] - cm).std() > 0 and (gb[i] - cm).std() > 0]
    return float(np.mean(rs)), float(np.mean(rr))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--adamson", required=True); ap.add_argument("--replogle", default="")
    ap.add_argument("--mods", default="25,100,400"); ap.add_argument("--top-genes", type=int, default=4000)
    ap.add_argument("--min-cells", type=int, default=80); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    import scanpy as sc
    out = {}

    for n_mod in [int(x) for x in args.mods.split(",")]:
        mod = build_modules(args.adamson, n_mod, args.top_genes)
        sizes = np.bincount(list(mod.values()))
        print(f"\n=== {n_mod} modules from Adamson control cells "
              f"(median size {np.median(sizes):.0f}, max {sizes.max()}) ===", flush=True)

        # ---------------- Adamson: cell-split ----------------
        a = sc.read_h5ad(args.adamson)
        if a.X.max() > 50:
            sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
        X = a.X.tocsr(); var = list(a.var_names.astype(str))
        lab = np.array([c.replace("+ctrl", "") for c in a.obs["condition"].astype(str).values])
        gsel = [g for g in var if g in mod]
        vpos = {g: i for i, g in enumerate(var)}
        cols = np.array([vpos[g] for g in gsel])
        groups = np.array([mod[g] for g in gsel])
        cmean = np.asarray(X[lab == "ctrl"].mean(0)).ravel()[cols]
        perts = [p for p in np.unique(lab) if p != "ctrl" and "+" not in p
                 and (lab == p).sum() >= 2 * args.min_cells]
        A_, B_ = [], []
        for p in perts:
            idx = np.flatnonzero(lab == p); rng.shuffle(idx); h = len(idx) // 2
            A_.append(np.asarray(X[idx[:h]].mean(0)).ravel()[cols] - cmean)
            B_.append(np.asarray(X[idx[h:2 * h]].mean(0)).ravel()[cols] - cmean)
        A_, B_ = np.stack(A_), np.stack(B_)
        gene_ids = np.arange(len(gsel))
        raw_g, res_g = reliability(A_, B_, gene_ids, rng)
        raw_m, res_m = reliability(A_, B_, groups, rng)
        rnd = rng.permutation(groups)                       # SAME bin sizes, random membership
        raw_r, res_r = reliability(A_, B_, rnd, rng)
        print(f"  adamson ({len(perts)} perts): gene-level res {res_g:+.4f} | "
              f"MODULES {res_m:+.4f} | random bins {res_r:+.4f}  -> module excess {res_m-res_r:+.4f}")
        out.setdefault(str(n_mod), {})["adamson"] = dict(gene=res_g, module=res_m, randbin=res_r)

        # ---------------- Replogle K562: guide-split ----------------
        if args.replogle:
            import h5py
            with h5py.File(args.replogle, "r") as h:
                Xr = h["X"][:]
                cats = [c.decode() if isinstance(c, bytes) else str(c)
                        for c in h["var/__categories/gene_name"][:]]
                rvar = [cats[i] if 0 <= i < len(cats) else "?" for i in h["var/gene_name"][:]]
                raw = [p.decode() if isinstance(p, bytes) else str(p)
                       for p in h["obs/gene_transcript"][:]]
            ok = np.isfinite(Xr).all(0); Xr = Xr[:, ok]; rvar = [g for g, o in zip(rvar, ok) if o]
            sym = [q.split("_")[1] if len(q.split("_")) > 2 else q for q in raw]
            by = defaultdict(list)
            for i, s in enumerate(sym):
                by[s].append(i)
            dup = [s for s, v in by.items() if len(v) >= 2]
            gsel2 = [g for g in rvar if g in mod]
            rpos = {g: i for i, g in enumerate(rvar)}
            c2 = np.array([rpos[g] for g in gsel2]); grp2 = np.array([mod[g] for g in gsel2])
            A2 = np.array([Xr[by[s][0]][c2] for s in dup]); B2 = np.array([Xr[by[s][1]][c2] for s in dup])
            _, res_g2 = reliability(A2, B2, np.arange(len(gsel2)), rng)
            _, res_m2 = reliability(A2, B2, grp2, rng)
            _, res_r2 = reliability(A2, B2, rng.permutation(grp2), rng)
            print(f"  replogle K562 ({len(dup)} genes, {len(gsel2)} shared): gene-level {res_g2:+.4f} | "
                  f"MODULES {res_m2:+.4f} | random bins {res_r2:+.4f}  -> excess {res_m2-res_r2:+.4f}")
            out[str(n_mod)]["replogle_k562"] = dict(gene=res_g2, module=res_m2, randbin=res_r2)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
