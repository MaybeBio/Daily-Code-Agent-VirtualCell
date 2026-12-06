"""Prior knowledge on the ensemble pseudobulk: gene sets, partners, signed topology.

14.8 put the board's gain in the pseudobulk profile: the agreement-shrunk
ensemble raised pds +0.064 and the mse member to 0.106. This asks whether
curated knowledge sharpens that profile further, in three forms, each blended
into the base as L' = (1 - lam) L + lam * prior (rows norm-matched first):

  * set   — GSVA/ssGSEA-style: a target's score on each gene set is the mean of
            its profile over the set's genes; the prior for gene g is the mean
            score of the sets containing g (Hallmark, KEGG, CORUM complexes).
  * mates — borrow measured profiles: the prior for target p is the mean
            ensemble profile of the targets sharing a CORUM complex / KEGG
            pathway with p (p itself excluded). Knowledge picks the neighbours,
            the numbers are measured.
  * topo  — SPIA / ROntoTools-style signed propagation of the knockdown over
            OmniPath signalling + DoRothEA regulons,
            sum_k alpha^k (A^T)^k (-e_p), k = 1..steps.

Scored with the stage57 pds construction on three truths, each against an
ensemble that excludes it: H1 (e7khsh4, all 300 targets), Jurkat (e10Jsh4) and
HepG2 (e10Hsh4), the latter two on their 400 strongest targets.

    python -m src.stage66_prior_knowledge
"""
import numpy as np
import pandas as pd
import scipy.sparse as sp
from pathlib import Path
from src.stage57_h1_bench import pool, pds

PROC = Path("data/proc")
RAW = Path("data/raw/pathways")
import sys
TRUTHS = [("h1", "e7khsh4", None), ("jurkat", "e10Jsh4", 400), ("hepg2", "e10Hsh4", 400)]
LAMS = [0.1, 0.25, 0.5, 1.0]


def gene_sets():
    sets = {}
    for line in open(RAW / "msigdb/h.all.gmt"):
        f = line.rstrip("\n").split("\t")
        sets[f[0]] = set(f[2:])
    names = {}
    for line in open(RAW / "kegg_gene_names.tsv"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 3 and f[1] == "CDS":
            names[f[0]] = f[3].split(";")[0].split(",")[0].strip()
    kegg = pd.read_csv(RAW / "kegg_path_gene.tsv", sep="\t", header=None, names=["path", "gene"])
    kegg["sym"] = kegg.gene.map(names)
    kegg = {f"KEGG:{k}": set(v.dropna()) for k, v in kegg.groupby("path").sym}
    cx = pd.read_parquet(PROC / "network/complexes.parquet")
    cx = cx[cx.sources.str.contains("CORUM")]
    corum = {f"CORUM:{n}": set(s.split("_")) for n, s in zip(cx.name, cx.components_genesymbols)}
    return {"hallmark": sets, "kegg": kegg, "corum": corum}


def membership(sets, genes, lo=3, hi=500):
    gi = {g: i for i, g in enumerate(genes)}
    rows, cols = [], []
    j = 0
    for s in sets.values():
        idx = [gi[g] for g in s if g in gi]
        if lo <= len(idx) <= hi:
            rows += idx
            cols += [j] * len(idx)
            j += 1
    return sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(genes), j))


def signed_graph(genes):
    gi = {g: i for i, g in enumerate(genes)}
    frames = []
    for f in ["omnipath_signalling", "dorothea"]:
        d = pd.read_parquet(PROC / f"network/{f}.parquet")
        s = d.consensus_stimulation.astype(int) - d.consensus_inhibition.astype(int)
        frames.append(pd.DataFrame({"a": d.source_genesymbol, "b": d.target_genesymbol, "s": s}))
    e = pd.concat(frames)
    e = e[(e.s != 0) & e.a.isin(gi) & e.b.isin(gi) & (e.a != e.b)].drop_duplicates(["a", "b"])
    A = sp.csr_matrix((e.s.astype(float), (e.a.map(gi), e.b.map(gi))), shape=(len(genes),) * 2)
    deg = np.asarray(abs(A).sum(0)).ravel()            # in-degree normalised, as SPIA does
    return A @ sp.diags(1 / np.maximum(deg, 1)), len(e)


def unit(X):
    return X / np.maximum(np.linalg.norm(X, axis=1, keepdims=True), 1e-12)


def score(X, Y):
    v = pds(X, Y)
    r = np.nanmean([np.corrcoef(a, b)[0, 1] if a.std() > 0 else np.nan for a, b in zip(X, Y)])
    return v, r


def run(truth, base, top, sets, rng=np.random.default_rng(0)):
    tP, tG, tL = pool(truth)
    bP, bG, bL = pool(base)
    d = np.load(PROC / f"bulk_profiles_{truth}.npz", allow_pickle=True)
    expressed = d["ctrl_mean"] >= 0.5 if "ctrl_mean" in d.files else np.ones(len(tG), bool)
    bpi = {p: i for i, p in enumerate(bP)}
    targets = [p for p in tP if p in bpi]
    ti = {p: i for i, p in enumerate(tP)}
    if top:
        nrm = np.nanmean(tL[[ti[p] for p in targets]] ** 2, 1)
        targets = [targets[i] for i in np.argsort(-nrm)[:top]]
    panel = set(tP)
    tgi = {g: i for i, g in enumerate(tG)}
    bgi = {g: i for i, g in enumerate(bG)}
    genes = [g for g in bG if g in tgi and g not in panel and expressed[tgi[g]]]
    gcol = np.array([bgi[g] for g in genes])
    Y = np.nan_to_num(tL[[ti[p] for p in targets]][:, [tgi[g] for g in genes]])
    full = np.nan_to_num(bL)                                       # all base targets, all genes
    rows = np.array([bpi[p] for p in targets])
    L = full[rows][:, gcol]
    base_v, base_r = score(L, Y)
    print(f"\n== truth {truth} vs {base}: {len(targets)} targets, {len(genes)} genes;"
          f" base pds {base_v.mean():.4f}  r {base_r:+.4f}")

    def report(name, prior, cover):
        prior = unit(prior) * np.linalg.norm(L, axis=1, keepdims=True)
        out = []
        for lam in LAMS:
            X = (1 - lam) * L + lam * prior
            v, r = score(X, Y)
            dv = v - base_v
            b = [dv[rng.integers(0, len(dv), len(dv))].mean() for _ in range(1000)]
            out.append(f"λ{lam:g} {dv.mean():+.4f} [{np.percentile(b, 2.5):+.3f},{np.percentile(b, 97.5):+.3f}] r{r - base_r:+.3f}")
        print(f"  {name:16s} covers {cover:4d}/{len(targets)}  " + "  ".join(out))

    # set: GSVA-like set scores, expanded back to genes
    for coll, S in sets.items():
        M = membership(S, genes)
        size = np.asarray(M.sum(0)).ravel()
        per_gene = np.asarray(M.sum(1)).ravel()
        score_ps = (M.T @ L.T).T / size                           # targets x sets
        prior = (M @ score_ps.T).T / np.maximum(per_gene, 1)
        report(f"set:{coll}", prior, len(targets))

    # mates: mean measured profile of the targets sharing a set with p
    for coll in ["corum", "kegg", "hallmark"]:
        if coll == "hallmark":
            continue
        S = sets[coll]
        Mp = membership(S, list(bP), lo=2, hi=60 if coll == "corum" else 200)
        Mt = Mp[rows]                                            # targets x sets
        W = (Mt @ Mp.T).tocsr()                                  # shared-set counts
        W[np.arange(len(rows)), rows] = 0
        W.eliminate_zeros()
        has = np.asarray(W.sum(1)).ravel() > 0
        Fu = unit(full[:, gcol])
        prior = np.asarray(W @ Fu)
        prior[~has] = L[~has]                                    # no mates: keep own
        report(f"mates:{coll}", prior, int(has.sum()))

    # topo: SPIA-style signed propagation over the union of base genes
    A, ne = signed_graph(list(bG))
    prior = np.zeros_like(L)
    for i, p in enumerate(targets):
        if p not in bgi:
            continue
        v = np.zeros(len(bG))
        v[bgi[p]] = -1.0
        acc = np.zeros(len(bG))
        for _ in range(3):
            v = 0.5 * (A.T @ v)
            acc += v
        prior[i] = acc[gcol]
    moved = (prior != 0).any(1)
    if moved.any():
        v, r = score(np.where(moved[:, None], prior, L), Y)
        print(f"  topo alone ({ne} signed edges): pds {v[moved].mean():.4f} on the {moved.sum()} moved"
              f" (base {base_v[moved].mean():.4f})")
    prior[~moved] = L[~moved]
    report("topo", prior, int(moved.sum()))


def main():
    sets = gene_sets()
    print({k: len(v) for k, v in sets.items()})
    for truth, base, top in [t for t in TRUTHS if len(sys.argv) < 2 or t[0] in sys.argv[1:]]:
        run(truth, base, top, sets)


if __name__ == "__main__":
    main()
