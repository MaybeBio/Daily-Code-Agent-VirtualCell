"""Can curated causal databases (SIGNOR, OmniPath) predict measured perturbation responses?

WHY THIS IS BEING RUN AGAIN. db_perturb.py already scored 12 OmniPath TF-target databases against
measured knockdown and got 0.50 (chance) for every one. That test is not valid: it ran on Replogle
K562, whose response barely reproduces (two guide sets against the same gene correlate r = 0.0099,
so the ceiling for ANY method is ~0.07). Scoring 0.50 against a broken ruler says nothing about the
database. This re-runs the question on datasets whose responses actually reproduce.

THREE QUESTIONS, in increasing order of what a positive answer would mean:

  membership  knock down g -> are g's annotated targets among the big responders?
              Weakest use, and the most confounded.
  DIRECTION   does the edge SIGN predict which way the target moves? Knock down an activator and the
              target should fall; knock down a repressor and it should rise. **No expression-derived
              method can do this at all** — it is the unique thing a curated database offers.
  propagation does signed k-step propagation beat the 1-step graph? This is the actual graph use.

DIRECTION OF THE INTERVENTION IS NOT A CONSTANT ACROSS DATASETS. Norman is CRISPR ACTIVATION — the
perturbed gene goes UP (98% of them, median +0.314) — while Papalexi, Dixit and Shifrut are loss of
function. So an activating edge predicts the target goes DOWN in the loss-of-function screens and UP
in Norman. Getting this backwards flips the sign of the whole direction result, so `lof` below was
MEASURED from each dataset (does the perturbed gene's own expression fall?) rather than taken from
the metadata, which only says "CRISPR" for all four.

FOUR CONFOUNDS, each of which manufactures a positive result if left ungated:

  1 GENE-INTRINSIC RESPONSIVENESS. Some genes respond to everything (Crow 2019 PNAS "DE prior",
    AUROC 0.83 alone). Curated databases point at well-studied, highly expressed, responsive genes,
    so they score well for the wrong reason. Killed by z-scoring DOWN columns.
  2 DEGREE / POPULARITY. A gene with many curated edges is a well-studied gene. Popularity already
    beat every model in this project. Killed by a DEGREE-MATCHED decoy null, not a random null.
  3 THE GENERIC RESPONSE. Two DIFFERENT perturbations correlate at 0.586 in Adamson. Most of any
    profile is shared. Killed by z-scoring ACROSS rows after the columns.
  4 CIRCULARITY. OmniPath's transcriptional layer is partly curated FROM perturbation experiments.
    SIGNOR is signalling literature and is cleaner. Reported separately, never merged into one score.

THE CONTROL THAT DECIDES IT: permuted source identity — score gene g's measured response using a
DIFFERENT perturbed gene's target set. That holds the database's degree, its literature bias and its
gene-set size fixed and destroys only the pairing. Everything is reported as (real - permuted).
"""
import os, sys, json, argparse, re
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED                                    # noqa: E402
from netdb_lib import load_signor, load_omnipath, merge         # noqa: E402

DBDIR = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/data/netdb/"
PERT = "/Users/ihorkendiukhov/biodyn-work/single_cell_mechinterp/data/perturb/"

DATASETS = {
    "papalexi": dict(path=PERT + "papalexi/PapalexiSatija2021_eccite_RNA.h5ad",
                     col="perturbation", strip_guide=True, ctrl=("control", "nt"), lof=True),
    "norman":   dict(path=PERT + "norman/NormanWeissman2019_filtered.h5ad",
                     col="perturbation", split="_", ctrl=("control", "ctrl"), lof=False),
    # NOTE: the *_symbols.h5ad files are NOT in GEARS "GENE+ctrl" form — conditions are plain gene
    # symbols and the control label is "control". Using the GEARS spec here finds 0 control cells AND
    # silently drops every single-gene perturbation, because each one would look like a double.
    "dixit13":  dict(path=PERT + "dixit/perturb_processed_symbols.h5ad",
                     col="condition", ctrl=("control",), lof=True),
    "dixit7":   dict(path=PERT + "dixit_7_days/perturb_processed_symbols.h5ad",
                     col="condition", ctrl=("control",), lof=True),
    "shifrut":  dict(path=PERT + "shifrut/perturb_processed_symbols.h5ad",
                     col="condition", ctrl=("control",), lof=True),
}


def load_perturb(spec, min_cells=25):
    """-> (R, RESID, genes, perts, ceiling). R is mean log1p(pert) - mean log1p(control) per gene.

    RESID strips the two nuisance terms in dE(g->h) = a(h) + b(g) + c(g,h) + noise: z DOWN columns
    first (a(h) is the larger term), then ACROSS rows. What is left is the perturbation-SPECIFIC part,
    which is the only thing worth predicting.
    """
    import scanpy as sc
    rng = np.random.default_rng(SEED)
    a = sc.read_h5ad(spec["path"])
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.tocsr()
    genes = [str(v) for v in a.var_names]
    raw = a.obs[spec["col"]].astype(str).values
    if spec.get("strip_guide"):
        lab = np.array([re.sub(r"g\d+$", "", x) for x in raw])
    elif spec.get("split"):
        lab = raw
    else:
        lab = raw
    low = np.array([x.lower() for x in lab])
    ctrl = np.flatnonzero(np.isin(low, spec["ctrl"]))
    if len(ctrl) < min_cells:
        raise SystemExit(f"only {len(ctrl)} control cells")
    cmean = np.asarray(X[ctrl].mean(0)).ravel()

    singles = {}
    for p in np.unique(lab):
        if p.lower() in spec["ctrl"]:
            continue
        if spec.get("split") and spec["split"] in p:      # doubles are a different question
            continue
        idx = np.flatnonzero(lab == p)
        if len(idx) >= min_cells:
            singles[p] = idx
    perts = sorted(singles)
    R = np.stack([np.asarray(X[singles[p]].mean(0)).ravel() - cmean for p in perts])

    # split-half over CELLS -> how much of this response is real at all
    h1, h2 = [], []
    for p in perts:
        i = singles[p].copy(); rng.shuffle(i); k = len(i) // 2
        h1.append(np.asarray(X[i[:k]].mean(0)).ravel() - cmean)
        h2.append(np.asarray(X[i[k:2 * k]].mean(0)).ravel() - cmean)
    r_half = float(np.nanmean([np.corrcoef(x, y)[0, 1] for x, y in zip(h1, h2)]))
    ceiling = float(np.sqrt(max(0.0, 2 * r_half / (1 + r_half))))   # Spearman-Brown then attenuation

    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(perts):                     # knocking down g lowers g: not regulation
        if p in gpos:
            R[i, gpos[p]] = np.nan
    A = np.abs(R)
    Z = (A - np.nanmean(A, 0, keepdims=True)) / (np.nanstd(A, 0, keepdims=True) + 1e-9)
    RESID = (Z - np.nanmean(Z, 1, keepdims=True)) / (np.nanstd(Z, 1, keepdims=True) + 1e-9)
    return R, RESID, genes, perts, ceiling, r_half


def auroc(pos, neg):
    if len(pos) < 3 or len(neg) < 3:
        return np.nan
    v = np.concatenate([pos, neg]); r = np.empty(len(v))
    o = np.argsort(v, kind="mergesort"); r[o] = np.arange(1, len(v) + 1)
    # average ranks for ties, otherwise a binary predictor is scored wrong
    _, inv, cnt = np.unique(v, return_inverse=True, return_counts=True)
    s = np.zeros(len(cnt)); np.add.at(s, inv, r); r = (s / cnt)[inv]
    n1 = len(pos)
    return float((r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * len(neg)))


def cboot(v, rng, B=2000):
    v = np.asarray([x for x in v if np.isfinite(x)], float)
    if len(v) < 3:
        return np.nan, np.nan, np.nan, len(v)
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)), len(v)


def propagate(graph, src, node_idx, steps, damp=0.5):
    """Signed k-step propagation from one source. Returns {node: signed score}.

    Sign multiplies along a path (inhibition of an inhibitor is activation), which is the whole point
    of using a signed database instead of an unsigned one. Unsigned edges (s=0) cannot propagate a
    direction, so they contribute magnitude with sign 0 and are dropped at the next hop.
    """
    cur = {src: 1.0}
    acc = defaultdict(float)
    for k in range(1, steps + 1):
        nxt = defaultdict(float)
        for u, w in cur.items():
            for v, s in graph.get(u, {}).items():
                if s == 0 or v == src:
                    continue
                nxt[v] += w * s
        if not nxt:
            break
        for v, w in nxt.items():
            acc[v] += (damp ** (k - 1)) * w
        cur = nxt
    return {v: w for v, w in acc.items() if v in node_idx}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True, choices=sorted(DATASETS))
    ap.add_argument("--min-targets", type=int, default=5)
    ap.add_argument("--n-perm", type=int, default=200, help="permuted-source draws per perturbation")
    ap.add_argument("--steps", type=int, default=3)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    R, RESID, genes, perts, ceiling, r_half = load_perturb(DATASETS[args.dataset])
    gset = set(genes); gpos = {g: j for j, g in enumerate(genes)}
    print(f"[{args.dataset}] {len(perts)} perturbations x {len(genes)} genes | "
          f"cell split-half r={r_half:.4f} -> a perfect method reaches ~{ceiling:.3f}", flush=True)

    sig = load_signor(DBDIR + "signor_human.tsv")
    ops = load_omnipath(DBDIR + "omnipath_signed.tsv")
    opt = load_omnipath(DBDIR + "omnipath_tf.tsv")
    opA = load_omnipath(DBDIR + "omnipath_tf.tsv", level_filter="A")
    UNION = merge(sig, ops, opt)
    DBS = [("SIGNOR", sig, 1), ("OmniPath signed causal", ops, 1),
           ("OmniPath transcriptional", opt, 1), ("DoRothEA level A", opA, 1),
           ("UNION 1-step", UNION, 1)]
    for k in range(2, args.steps + 1):
        DBS.append((f"UNION {k}-step signed", UNION, k))

    # in-degree over MEASURED genes only — the quantity the decoy null has to match
    indeg = defaultdict(int)
    for u, tg in UNION.items():
        for v in tg:
            if v in gset:
                indeg[v] += 1
    deg_arr = np.array([indeg.get(g, 0) for g in genes], float)
    # bucket genes by in-degree so a decoy set can be drawn with the same popularity profile
    order = np.argsort(deg_arr); nb = 20
    bucket = np.empty(len(genes), int)
    for b, chunk in enumerate(np.array_split(order, nb)):
        bucket[chunk] = b
    by_bucket = [np.flatnonzero(bucket == b) for b in range(nb)]

    out = {"_meta": dict(dataset=args.dataset, n_pert=len(perts), n_genes=len(genes),
                         cell_split_half=r_half, ceiling=ceiling)}
    print(f"\n{'database':<26}{'n':>4}{'membership AUROC':>19}{'vs permuted':>14}"
          f"{'vs degree-matched':>19}{'DIR':>10}{'shuffled':>10}{'excess':>9}{'95% CI':>18}")
    print("-" * 128)

    for nm, G, steps in DBS:
        mem_real, mem_perm, mem_deg, dir_acc = [], [], [], []
        dir_shuf, frac_pos_edge, frac_down = [], [], []
        usable = [p for p in perts if p in G]
        for p in usable:
            i = perts.index(p)
            resid = RESID[i]; raw = R[i]
            fin = np.isfinite(resid) & np.isfinite(raw)
            if fin.sum() < 100:
                continue
            sc_map = propagate(G, p, gpos, steps) if steps > 1 else \
                {v: s for v, s in G[p].items() if v in gpos}
            tg = {v: s for v, s in sc_map.items() if fin[gpos[v]]}
            if len(tg) < args.min_targets:
                continue
            idx = np.flatnonzero(fin)
            hi = resid[idx] >= np.quantile(resid[idx], 0.90)
            lo = resid[idx] <= np.quantile(resid[idx], 0.50)
            memb = np.array([1.0 if genes[j] in tg else 0.0 for j in idx])
            a_real = auroc(memb[hi], memb[lo])
            if not np.isfinite(a_real):
                continue
            mem_real.append(a_real)

            # CONTROL 1 — permuted source: same database, wrong pairing
            others = [q for q in usable if q != p]
            acc = []
            for q in rng.choice(others, size=min(args.n_perm, len(others)), replace=False):
                m2 = propagate(G, q, gpos, steps) if steps > 1 else \
                    {v: s for v, s in G[q].items() if v in gpos}
                m2 = {v for v in m2 if fin[gpos[v]]}
                if len(m2) < args.min_targets:
                    continue
                mv = np.array([1.0 if genes[j] in m2 else 0.0 for j in idx])
                acc.append(auroc(mv[hi], mv[lo]))
            if acc:
                mem_perm.append(np.nanmean(acc))

            # CONTROL 2 — degree-matched decoys: same size, same in-degree profile, random identity
            tpos = np.array([gpos[v] for v in tg])
            acc = []
            for _ in range(min(args.n_perm, 100)):
                pick = []
                for b in bucket[tpos]:
                    cand = by_bucket[b]
                    if len(cand):
                        pick.append(cand[rng.integers(0, len(cand))])
                dv = np.zeros(len(genes)); dv[np.array(pick, int)] = 1.0
                mv = dv[idx]
                acc.append(auroc(mv[hi], mv[lo]))
            if acc:
                mem_deg.append(np.nanmean(acc))

            # DIRECTION — the unique claim. Knockdown removes g, so if g ACTIVATES h (s=+1) then h
            # should FALL: predicted sign of the measured change is -s. Only scored on targets whose
            # measured change is in the top quartile, because sign on a near-zero change is a coin flip.
            sgn = [(v, s) for v, s in tg.items() if s != 0]
            if len(sgn) >= args.min_targets:
                mags = np.array([abs(raw[gpos[v]]) for v, _ in sgn])
                keep = mags >= np.quantile(mags, 0.75)
                sel = [(v, s) for (v, s), k in zip(sgn, keep) if k and raw[gpos[v]] != 0]
                if len(sel) >= 3:
                    obs = np.array([np.sign(raw[gpos[v]]) for v, _ in sel])
                    # loss of function REMOVES the regulator, so an activating edge predicts a FALL;
                    # gain of function (Norman, CRISPRa) predicts a RISE. See the module docstring.
                    flip = -1.0 if DATASETS[args.dataset].get("lof", True) else 1.0
                    pred = np.array([flip * np.sign(s) for _, s in sel])
                    dir_acc.append(float((obs == pred).mean()))
                    # CONTROL 3 — SIGN SHUFFLE. Keeps the same targets, the same measured changes and
                    # the same MULTISET of predicted signs; destroys only which sign goes with which
                    # target. If most edges are activating and most responses are downward, always
                    # guessing "down" already scores high — this is what separates that from real
                    # per-edge knowledge. It is the direction analogue of the permuted-source control.
                    sh = [float((obs == pred[rng.permutation(len(pred))]).mean())
                          for _ in range(200)]
                    dir_shuf.append(float(np.mean(sh)))
                    # marginals, so the reader can see how lopsided the problem is
                    frac_pos_edge.append(float((np.array([s for _, s in sel]) > 0).mean()))
                    frac_down.append(float((obs < 0).mean()))

        m, l, h, n = cboot(mem_real, rng)
        pm = np.nanmean(mem_perm) if mem_perm else np.nan
        dg = np.nanmean(mem_deg) if mem_deg else np.nan
        d, dl, dh, nd = cboot(dir_acc, rng)
        # paired excess over the sign-shuffled control, bootstrapped on the PAIRED difference
        pair = [x - y for x, y in zip(dir_acc, dir_shuf)]
        de, del_, deh, _ = cboot(pair, rng)
        star = "*" if np.isfinite(del_) and del_ > 0 else " "
        print(f"{nm:<26}{n:>4}{m:>13.4f}{f'[{l:.3f},{h:.3f}]':>17}"
              f"{m - pm:>+14.4f}{m - dg:>+19.4f}{d:>10.4f}"
              f"{np.nanmean(dir_shuf) if dir_shuf else np.nan:>10.4f}"
              f"{de:>+9.4f}{f'[{del_:+.3f},{deh:+.3f}]':>18}{star}")
        out[nm] = dict(n_pert=n, membership=[m, l, h], permuted=float(pm), degree_matched=float(dg),
                       excess_vs_permuted=float(m - pm), excess_vs_degree=float(m - dg),
                       direction=[d, dl, dh], n_dir=nd,
                       direction_signshuffled=float(np.nanmean(dir_shuf)) if dir_shuf else None,
                       direction_excess=[de, del_, deh],
                       frac_activating_edges=float(np.nanmean(frac_pos_edge)) if frac_pos_edge else None,
                       frac_targets_down=float(np.nanmean(frac_down)) if frac_down else None)

    # BASELINES the database has to beat. Responsiveness is the one that has killed everything before.
    print("-" * 128)
    A_ = np.abs(R)
    base = {}
    for bnm, vec in (("gene responsiveness prior", None), ("database in-degree", deg_arr)):
        acc = []
        for i, p in enumerate(perts):
            if vec is None:
                # LEAVE ONE OUT: averaging over all perturbations would include the one being scored
                keep = np.ones(len(perts), bool); keep[i] = False
                v_i = np.nanmean(A_[keep], 0)
            else:
                v_i = vec
            resid = RESID[i]; fin = np.isfinite(resid) & np.isfinite(v_i)
            idx = np.flatnonzero(fin)
            if len(idx) < 100:
                continue
            hi = resid[idx] >= np.quantile(resid[idx], 0.90)
            lo = resid[idx] <= np.quantile(resid[idx], 0.50)
            acc.append(auroc(v_i[idx][hi], v_i[idx][lo]))
        m, l, h, n = cboot(acc, rng)
        print(f"{bnm:<26}{n:>4}{m:>13.4f}{f'[{l:.3f},{h:.3f}]':>17}   (baseline, no pairing used)")
        base[bnm] = dict(auroc=[m, l, h], n=n)
    out["_baselines"] = base
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
