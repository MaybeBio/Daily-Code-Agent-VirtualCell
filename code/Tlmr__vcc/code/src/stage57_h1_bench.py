"""Donor benchmark on the board's own platform: public screens -> VCC 2025 H1.

Every donor decision so far was scored on the Nadig Jurkat and HepG2 screens,
which come from the same lab and pipeline as K562 gwps, so K562 plays at home
there. The 2025 H1 screen was made by Arc on 10x Flex, like the 2026
reference, and no donor shares its pipeline. This scores donors against it
with the official pds construction on pseudobulk profiles:

  * cosine distance between a donor's profile for target p and H1's measured
    effect of every target q, over the genes both carry, with all panel
    targets' own genes removed (the scorer's `exclusion_scope: panel`);
  * PDS_p = 1 - rank of the true match / (n - 1), ties at midrank.

Deltas are paired against the first donor listed, with a 95% bootstrap
interval over targets. It is the pds metric minus emission noise, so it ranks donors, not entries.
All donors are compared on the SAME targets (those every listed donor covers),
because pds depends on the panel.

    python -m src.stage57_h1_bench gwps hct116 hek293t gwps+hct116 gwps:c ...

`--common-genes` scores every donor on the genes all of them carry.
`a+b` averages donors gene-wise where each measures the gene (equal weights,
`a*2+b` for weights); a `:c` suffix centres a donor first (subtracts its mean
effect over all of its own targets, the target's own gene left out); `:z` centres
and scales each gene to unit sd over the screen's targets, `:s` centres and scales
the screen to unit median target norm.
"""
import sys
import numpy as np
from pathlib import Path

PROC = Path("data/proc")
_cache = {}


def pool(name):
    if name in _cache:
        return _cache[name]
    base, centre = (name[:-2], name[-1]) if name[-2:] in (":c", ":z", ":s") else (name, False)
    d = np.load(PROC / f"bulk_profiles_{base}.npz", allow_pickle=True)
    P, G, L = d["perts"].astype(str), d["genes"].astype(str), d["logfc"].astype(np.float64)
    L = np.where(np.isfinite(L), L, np.nan)
    if centre:
        gi = {g: i for i, g in enumerate(G)}
        M = L.copy()
        for i, p in enumerate(P):
            if p in gi:
                M[i, gi[p]] = np.nan
        L = L - np.nanmean(M, 0)
        if centre == "z":    # and scale each gene to unit sd over the screen's targets
            L = L / np.maximum(np.nanstd(np.where(np.isnan(M), np.nan, L), 0), 1e-6)
        elif centre == "s":  # and scale the whole screen to unit median target norm
            L = L / np.median(np.linalg.norm(np.nan_to_num(L), axis=1))
    _cache[name] = (P, G, L)
    return _cache[name]


def combo(spec):
    parts = []
    for term in spec.split("+"):
        w = 1.0
        if "*" in term:
            term, w = term.split("*")
            w = float(w)
        parts.append((pool(term), w))
    perts = sorted(set().union(*[set(p[0][0]) for p in parts]))
    genes = sorted(set().union(*[set(p[0][1]) for p in parts]))
    pi = {p: i for i, p in enumerate(perts)}
    gi = {g: i for i, g in enumerate(genes)}
    num = np.zeros((len(perts), len(genes)))
    den = np.zeros_like(num)
    for (P, G, L), w in parts:
        r = np.array([pi[p] for p in P])
        c = np.array([gi[g] for g in G])
        ok = np.isfinite(L)
        num[np.ix_(r, c)] += w * np.where(ok, L, 0)
        den[np.ix_(r, c)] += w * ok
    out = np.where(den > 0, num / np.maximum(den, 1e-12), np.nan)
    return np.array(perts), np.array(genes), out


def pds(pred, truth):
    """pred, truth: (n, G) on the same targets and genes, no NaN."""
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    D = 1 - pn @ tn.T
    diag = np.diag(D)[:, None]
    k = (D < diag).sum(1) + 0.5 * ((D == diag).sum(1) - 1)
    return 1 - k / (len(D) - 1)


def main(specs, truth_name="h1", min_ctrl=0.5, common_genes=False):
    tP, tG, tL = pool(truth_name)
    d = np.load(PROC / f"bulk_profiles_{truth_name}.npz", allow_pickle=True)
    expressed = d["ctrl_mean"] >= min_ctrl if "ctrl_mean" in d.files else np.ones(len(tG), bool)
    donors = {s: combo(s) for s in specs}
    common = set(tP)
    for P, _, _ in donors.values():
        common &= set(P)
    common = sorted(common)
    panel = set(tP)
    print(f"truth {truth_name}: {len(tP)} targets; {len(common)} covered by every donor; "
          f"{expressed.sum()} genes expressed >= {min_ctrl} UMI/cell")
    ti = {p: i for i, p in enumerate(tP)}
    tgi = {g: i for i, g in enumerate(tG)}
    shared = set.intersection(*[set(G) for _, G, _ in donors.values()]) if common_genes else None
    first = None
    for s, (P, G, L) in donors.items():
        pi = {p: i for i, p in enumerate(P)}
        genes = [g for g in G if g in tgi and g not in panel and expressed[tgi[g]]
                 and (shared is None or g in shared)]
        gpos = {g: i for i, g in enumerate(G)}
        gcol = np.array([gpos[g] for g in genes])
        X = L[[pi[p] for p in common]][:, gcol]
        Y = tL[[ti[p] for p in common]][:, [tgi[g] for g in genes]]
        X = np.nan_to_num(X)
        v = pds(X, Y)
        r = np.nanmean([np.corrcoef(a, b)[0, 1] for a, b in zip(X, Y)])
        if first is None:
            first, delta = v, ""
        else:
            rng = np.random.default_rng(0)
            b = [(v - first)[rng.integers(0, len(v), len(v))].mean() for _ in range(2000)]
            delta = f"  Δ {v.mean() - first.mean():+.4f} [{np.percentile(b, 2.5):+.4f}, {np.percentile(b, 97.5):+.4f}]"
        print(f"  {s:36s} genes {len(genes):5d}  pds {v.mean():.4f}  (median {np.median(v):.3f})"
              f"  r {r:+.4f}{delta}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    main(args, common_genes="--common-genes" in sys.argv)
