"""Step 34. The honest null for the pathway result. Permute the survival labels, not the genes.

The problem this fixes
  Step 33 reported FDR 0.00 for a dozen translation pathways. Those pathways are not independent.
  They are built from overlapping sets of genes, and translation genes are among the most tightly
  co-expressed genes in any dataset. GSEA's own null shuffles gene labels, which destroys that
  co-expression and therefore makes a coherent module look far more surprising than it is. This is
  a known and well documented weakness of gene permutation, not a quirk of this dataset.

  The null that does not have this problem shuffles the survival values across the 43 RGC types.
  Gene to gene correlation is left exactly as it is, because the expression matrix is untouched,
  and the only thing destroyed is the link between a type's expression and its fate, which is the
  thing being tested. If a pathway still stands out against this null, it is real.

  The same logic is why the curated 12-gene programmes in step 27 did not reach significance while
  step 33 showed FDR 0.00 for the pathways those genes came from. The two tests ask different
  questions, and this script settles which answer to report.

What it does
  1. Rebuilds the same gene ranking step 33 used, by correlating each gene with survival.
  2. Computes the enrichment score for the pathways being checked.
  3. Shuffles the survival vector across types, rebuilds the whole ranking, and recomputes every
     enrichment score. A thousand times.
  4. Reports, for each pathway, the fraction of shuffles that reached an enrichment score as
     extreme as the real one. That fraction is the P value worth quoting.

Outputs (results/34_label_permutation/)
    label_permutation.csv   observed ES, permutation P, BH FDR, for every pathway checked
    p1_null                 the null distribution against the observed value, for the top pathways

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 34_gsea_label_permutation.py
    python 34_gsea_label_permutation.py --direction baseline --n-perm 2000
    python 34_gsea_label_permutation.py --exclude-pattern "^(Rps|Rpl|Mrps|Mrpl)"

Run step 33 first, since the pathways checked here are read from its output.
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import json
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager
from statsmodels.stats.multitest import multipletests

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--direction", default="both", choices=["both", "baseline", "induction"])
ap.add_argument("--n-check", type=int, default=15, help="pathways from each end of step 33")
ap.add_argument("--n-perm", type=int, default=1000)
ap.add_argument("--min-pct", type=float, default=0.05)
ap.add_argument("--exclude-pattern", default="^(Rps|Rpl|Mrps|Mrpl)",
                help="genes left out of the ranking. The default drops ribosomal proteins, which "
                     "is what step 33 should also have been run with")
ap.add_argument("--min-size", type=int, default=15)
ap.add_argument("--max-size", type=int, default=500)
ap.add_argument("--seed", type=int, default=0)
A = ap.parse_args()

ROOT = Path(A.root)
PROC = ROOT / "data" / "processed"
SETS = ROOT / "data" / "gene_sets"
GSEA = ROOT / "results" / "33_pathway_enrichment"
OUT = ROOT / "results" / "34_label_permutation"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
EPS = 0.05
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for d in (_P.FONT_DIR, Path("/mnt/c/Windows/Fonts")):
            for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
                if (d / fn).exists():
                    font_manager.fontManager.addfont(str(d / fn))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    if [f for f in fonts if not f.startswith(b"Arial")]:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts")
    print(f"    saved {stem}")


def short(s, n=44):
    s = re.sub(r"\s*R-HSA-\d+$", "", re.sub(r"\s*\(GO:\d+\)$", "", str(s)))
    return s if len(s) <= n else s[:n - 1] + "\u2026"


# ---------------------------------------------------------------- 1. the matrices
print("[1] rebuilding the ranking step 33 used")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
pct_df = pd.read_csv(PROC / "pseudobulk_pct.csv.gz", index_col=0, header=[0, 1])
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y = np.log2(surv.clip(lower=0.02))
have_early = [t for t in EARLY if t in set(mean_df.columns.get_level_values(1))]
use = [t for t in y.index if (t, "control") in mean_df.columns]
yv = y.reindex(use).to_numpy()
ctrl = mean_df.loc[:, [(t, "control") for t in use]].set_axis(use, axis=1)
early = sum(mean_df.loc[:, [(t, p) for t in use]].set_axis(use, axis=1) for p in have_early) \
    / len(have_early)
ind = np.log2((early + EPS) / (ctrl + EPS))

keep = pct_df.max(axis=1) >= A.min_pct
if A.exclude_pattern:
    bad = keep.index.to_series().str.match(A.exclude_pattern, case=True).fillna(False)
    print(f"    {int((keep & bad).sum()):,} genes matching {A.exclude_pattern} excluded")
    keep = keep & ~bad
ctrl = ctrl[keep.reindex(ctrl.index).fillna(False)]
ind = ind[keep.reindex(ind.index).fillna(False)]
MAT = {"baseline": ctrl.to_numpy(float), "induction": np.nan_to_num(ind.to_numpy(float))}
GENES = {"baseline": np.array(ctrl.index), "induction": np.array(ind.index)}
print(f"    {len(use)} types, {ctrl.shape[0]:,} genes")


def spearman_vs(M, yy):
    """Every gene against one survival vector, in one matrix multiplication. The gene ranks do not
    depend on the labels, so they are computed once by the caller and reused."""
    ry = pd.Series(yy).rank().to_numpy()
    ry = ry - ry.mean()
    num = M @ ry
    den = np.sqrt((M ** 2).sum(1) * (ry ** 2).sum())
    with np.errstate(divide="ignore", invalid="ignore"):
        return num / np.where(den > 0, den, np.nan)


RANKMAT = {d: (lambda R: R - R.mean(1, keepdims=True))(pd.DataFrame(MAT[d]).rank(axis=1).to_numpy())
           for d in MAT}

# ---------------------------------------------------------------- 2. gene sets and pathways
print("[2] the pathways to check, from step 33")
gene_sets = {}
for f in sorted(SETS.glob("*.mouse.json")):
    gene_sets.update(json.loads(f.read_text()))
if not gene_sets:
    raise SystemExit(f"no cached gene set libraries in {SETS}. Run 33_pathway_enrichment.py first.")
print(f"    {len(gene_sets):,} sets available")

DIRS = ["baseline", "induction"] if A.direction == "both" else [A.direction]


def enrichment_score(order_idx, in_set, weights):
    """The weighted running sum of GSEA, for one ranking and one set. order_idx orders genes from
    the most positive score to the most negative."""
    hit = in_set[order_idx]
    w = np.where(hit, weights[order_idx], 0.0)
    tot = w.sum()
    if tot <= 0 or hit.sum() == 0 or hit.all():
        return 0.0
    run = np.cumsum(w / tot - (~hit) / max((~hit).sum(), 1))
    i = int(np.argmax(np.abs(run)))
    return float(run[i])


rows = []
nulls = {}
rng = np.random.default_rng(A.seed)
for d in DIRS:
    src = GSEA / f"gsea_{d}.csv"
    if not src.exists():
        print(f"    [!] {src.name} not found, skipping {d}")
        continue
    g33 = pd.read_csv(src)
    g33["NES"] = pd.to_numeric(g33["NES"], errors="coerce")
    g33 = g33.dropna(subset=["NES"]).sort_values("NES")
    g33["Term"] = g33["Term"].astype(str).str.strip()
    # gseapy sometimes prefixes the term with the library it came from, as "Library__Pathway".
    lookup = {k.strip(): k for k in gene_sets}
    lookup.update({k.strip().lower(): k for k in gene_sets})

    def find(term):
        for cand in (term, term.strip(), term.strip().lower(), term.split("__")[-1].strip(),
                     term.split("__")[-1].strip().lower()):
            if cand in lookup:
                return lookup[cand]
        return None

    wanted = list(dict.fromkeys(list(g33.head(A.n_check)["Term"]) + list(g33.tail(A.n_check)["Term"])))
    genes_d = GENES[d]
    # The Enrichr libraries store symbols in upper case even for the mouse versions, while the
    # matrix carries mouse symbols in title case. Matching has to ignore case or nothing intersects.
    pos = {}
    for i, g in enumerate(genes_d):
        pos.setdefault(str(g).upper(), i)
    members, unmatched, wrong_size = {}, [], []
    for t in wanted:
        key = find(t)
        if key is None:
            unmatched.append(t)
            continue
        idx = sorted({pos[str(g).upper()] for g in gene_sets[key] if str(g).upper() in pos})
        if not (A.min_size <= len(idx) <= A.max_size):
            wrong_size.append((t, len(idx)))
            continue
        m = np.zeros(len(genes_d), bool)
        m[idx] = True
        members[t] = m
    print(f"[3] {d}: {len(members)} pathways, {A.n_perm:,} label shuffles")
    if unmatched:
        print(f"    [!] {len(unmatched)} term(s) not found among the cached gene sets, for example "
              f"{unmatched[:3]}")
    if wrong_size:
        print(f"    [!] {len(wrong_size)} term(s) outside the {A.min_size} to {A.max_size} gene "
              f"range after intersecting with the expressed genes, for example "
              f"{wrong_size[:3]}. Lower --min-size if the sets are small.")
    if not members:
        print(f"    nothing left to test for {d}, skipping")
        continue

    rho = spearman_vs(RANKMAT[d], yv)
    rho = np.nan_to_num(rho)
    order = np.argsort(-rho)
    obs = {t: enrichment_score(order, m, np.abs(rho)) for t, m in members.items()}

    null = {t: np.empty(A.n_perm) for t in members}
    for k in range(A.n_perm):
        yp = rng.permutation(yv)
        rp = np.nan_to_num(spearman_vs(RANKMAT[d], yp))
        op = np.argsort(-rp)
        wp = np.abs(rp)
        for t, m in members.items():
            null[t][k] = enrichment_score(op, m, wp)
        if (k + 1) % max(A.n_perm // 5, 1) == 0:
            print(f"    {k + 1:,} of {A.n_perm:,}")

    for t in members:
        o = obs[t]
        n = null[t]
        # One sided on the observed direction, with the usual plus one so P is never exactly zero.
        p = float(((n >= o).sum() + 1) / (len(n) + 1)) if o > 0 else \
            float(((n <= o).sum() + 1) / (len(n) + 1))
        rows.append({"direction": d, "Term": t, "n_genes": int(members[t].sum()),
                     "observed_ES": o, "null_mean": float(n.mean()), "null_sd": float(n.std()),
                     "p_label_permutation": p,
                     "gsea_FDR_gene_permutation": float(pd.to_numeric(
                         g33.loc[g33.Term == t, "FDR q-val"], errors="coerce").iloc[0])
                     if (g33.Term == t).any() else np.nan})
    nulls[d] = (obs, null)

res = pd.DataFrame(rows)
if res.empty:
    raise SystemExit("nothing was tested. Check that step 33 wrote its csv files.")
res["fdr_label_permutation"] = np.nan
for d in res.direction.unique():
    m = res.direction == d
    res.loc[m, "fdr_label_permutation"] = multipletests(res.loc[m, "p_label_permutation"],
                                                        method="fdr_bh")[1]
res = res.sort_values(["direction", "p_label_permutation"])
res.round(5).to_csv(OUT / "label_permutation.csv", index=False)

print("\n[4] the comparison that matters")
for d in res.direction.unique():
    sub = res[res.direction == d]
    surv_n = int((sub.fdr_label_permutation < 0.05).sum())
    print(f"    {d}: {surv_n} of {len(sub)} pathways survive the label permutation at FDR < 0.05")
    for _, r in sub.head(6).iterrows():
        flag = "holds" if r["fdr_label_permutation"] < 0.05 else "does not hold"
        print(f"      {short(r['Term'], 46):46s} ES {r['observed_ES']:+.3f}  "
              f"P {r['p_label_permutation']:.4f}  gene-perm FDR "
              f"{r['gsea_FDR_gene_permutation']:.3f}  {flag}")

# ---------------------------------------------------------------- figure
for d, (obs, null) in nulls.items():
    sub = res[res.direction == d].head(6)
    if sub.empty:
        continue
    n = len(sub)
    fig, axes = plt.subplots(1, n, figsize=(2.5 * n + 0.4, 2.9), squeeze=False)
    for j, (_, r) in enumerate(sub.iterrows()):
        ax = axes[0][j]
        t = r["Term"]
        col = RED if r["observed_ES"] < 0 else BLUE
        ax.hist(null[t], bins=34, color=GREY, edgecolor="white", lw=0.3)
        ax.axvline(r["observed_ES"], color=col, lw=2.0)
        ax.set_title(f"{short(t, 30)}\nP {r['p_label_permutation']:.3f}", fontsize=8)
        ax.set_xlabel("enrichment score", fontsize=8)
        if j == 0:
            ax.set_ylabel(f"shuffles (of {A.n_perm:,})", fontsize=8)
        ax.tick_params(labelsize=7)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle(f"{'Uninjured level' if d == 'baseline' else 'Injury induction'}, "
                 f"survival labels shuffled across the {len(use)} types", fontsize=11, y=1.02)
    fig.tight_layout()
    save(fig, f"p1_null_{d}")

print(f"\n[5] done. {OUT}")
print("    quote the label permutation P. If a pathway holds here, the co-expression objection is")
print("    answered. If it does not, say so, and report the enrichment as suggestive.")
